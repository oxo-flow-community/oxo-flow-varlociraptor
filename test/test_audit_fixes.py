#!/usr/bin/env python3
"""Executed regression tests for the port fixes (deterministic fixtures).

Runs offline with the standard library; pandas is used only for the optional
ordering check when available.  Shell-behavior tests extract the actual rule
shells from modules/*.oxoflow and run them with deterministic stub tools.
"""

import importlib.util
import json
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile
import types
import unittest
import warnings

ROOT = pathlib.Path(__file__).resolve().parent.parent
CHECKER = ROOT / "test" / "check_audit_contracts.py"


def load_module_path(path, name):
    spec = importlib.util.spec_from_file_location(name, str(path))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


CHECK = load_module_path(CHECKER, "check_audit_contracts")
RULES = CHECK.load_rules(ROOT)
try:
    import tomllib
except ModuleNotFoundError:  # pragma: no cover - Python < 3.11
    tomllib = None


def shell_of(rule):
    return CHECK.shell_of(RULES[rule][1])


CONFIG_DEFAULTS = {
    "sample_id": "SRR702070",
    "group_name": "SRR702070_group",
    "sample_alias": "tumor",
    "sample_platform": "ILLUMINA",
    "sample_purity": "1.0",
    "umi_read": "",
    "datatype": "dna",
    "calling": "variants",
    "scenario_file": "",
    "delly_excluded_regions": "",
}


def render_config(shell, **overrides):
    """Substitute the workflow config placeholders a render test cares about."""
    values = dict(CONFIG_DEFAULTS)
    values.update(overrides)
    for key, value in values.items():
        shell = shell.replace("{config." + key + "}", str(value))
    return shell


def toml_shell(module, rule):
    """Shell string exactly as the engine's TOML parser unescapes it."""
    if tomllib is None:
        raise unittest.SkipTest("tomllib (Python 3.11+) unavailable")
    data = tomllib.loads((ROOT / "modules" / module).read_text())
    for entry in data.get("rules", []):
        if entry.get("name") == rule:
            return entry.get("shell", "")
    raise AssertionError(f"{module}: rule {rule} not found")


class AnnotationFilterTest(unittest.TestCase):
    def test_filter_keeps_high_impact_symbol_hits(self):
        genes = {
            line.strip()
            for line in (ROOT / "config" / "super_interesting_genes.tsv").read_text().splitlines()
            if line.strip()
        }
        self.assertEqual(genes, {"MSH6", "DDB2"})
        fixture = ROOT / "test" / "data" / "candidate-filter.vcf"
        kept = set()
        for line in fixture.read_text().splitlines():
            if line.startswith("#") or not line.strip():
                continue
            fields = line.split("\t")
            ann = fields[7].split("ANN=")[1].split(",")
            for entry in ann:
                parts = entry.split("|")
                if len(parts) > 5 and parts[2] == "HIGH" and parts[3] in genes:
                    kept.add(fields[2])
                    break
        self.assertEqual(kept, {"high_modifier", "high_moderate"})
        # The old Ensembl-ID list would keep nothing against the SYMBOL filter.
        old_genes = {"ENSG00000116062", "ENSG00000134574"}
        old_kept = set()
        for line in fixture.read_text().splitlines():
            if line.startswith("#") or not line.strip():
                continue
            fields = line.split("\t")
            for entry in fields[7].split("ANN=")[1].split(","):
                parts = entry.split("|")
                if len(parts) > 5 and parts[2] == "HIGH" and parts[3] in old_genes:
                    old_kept.add(fields[2])
        self.assertEqual(old_kept, set())
        self.assertIn("ANN['SYMBOL'] in AUX['super_interesting_genes']", shell_of("filter_by_annotation"))


class TableAndSortingTest(unittest.TestCase):
    def test_table_header_expression_and_sorting(self):
        header_expr = CHECK.re.search(
            r'--header\s+\\\s*\n\s*"([^"]+)"\s+\\\s*\n\s*"([^"]+)"',
            shell_of("vembrane_table"),
        )
        self.assertIsNotNone(header_expr)
        headers = [x.strip() for x in header_expr.group(1).split(",")]
        exprs = [x.strip() for x in header_expr.group(2).split(",")]
        self.assertEqual(len(headers), 35)
        self.assertEqual(len(exprs), 35)
        idx = headers.index("swissprot")
        self.assertEqual(exprs[idx], "ANN['SWISSPROT']")
        self.assertEqual(headers[idx + 1], "end position")
        sorting = json.loads(
            CHECK.re.search(r"--sorting '([^']+)'", shell_of("process_call_tables")).group(1)
        )
        self.assertEqual(sorting, ["binned max vaf", "impact", "revel"])

    def test_sorting_order_when_pandas_available(self):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                import pandas as pd
        except Exception as exc:  # pragma: no cover - optional local toolchain
            self.skipTest(f"pandas unavailable: {exc}")
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                script = load_module_path(ROOT / "scripts" / "process-call-tables.py", "pct")
                frame = pd.DataFrame(
                    {
                        "binned max vaf": pd.Categorical(["low", "high", "medium"], ["low", "medium", "high"]),
                        "impact": pd.Categorical(["HIGH", "MODERATE", "HIGH"], ["MODIFIER", "LOW", "MODERATE", "HIGH"]),
                        "revel": [0.9, 0.2, 0.7],
                    }
                )
                original = list(frame.index)
                script.sort_calls(frame, ["binned max vaf", "impact", "revel"])
                self.assertEqual(list(frame.index), [1, 2, 0])
                old = pd.DataFrame(
                    {
                        "binned max vaf": pd.Categorical(["low", "high", "medium"], ["low", "medium", "high"]),
                        "impact": pd.Categorical(["HIGH", "MODERATE", "HIGH"], ["MODIFIER", "LOW", "MODERATE", "HIGH"]),
                        "revel": [0.9, 0.2, 0.7],
                    }
                )
                script.sort_calls(old, [])
                self.assertEqual(list(old.index), original)
        except ImportError:
            self.skipTest("pandas unavailable")


class MutationalContextTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mod = load_module_path(ROOT / "scripts" / "create_mutational_context.py", "ctx_mod")

    def fake_record(self, chrom, pos, ref, alts, af=0.5, alias="tumor"):
        return types.SimpleNamespace(
            chrom=chrom,
            pos=pos,
            ref=ref,
            alts=alts,
            samples={alias: {"AF": [af]}},
        )

    def test_collect_substitutions_and_errors(self):
        ref = [types.SimpleNamespace(id="2", seq="ACGTACGTAC")]
        log = open(os.devnull, "w")
        try:
            ok = self.mod.collect_substitutions(
                [self.fake_record("2", 2, "C", ("T",), 0.25)], iter(ref), "tumor", log
            )
            self.assertEqual(ok, [("ACG", "T", 0.25)])
            with self.assertRaises(self.mod.ContextError):
                self.mod.collect_substitutions(
                    [self.fake_record("2", 2, "A", ("T",))], iter(ref), "tumor", log
                )
            with self.assertRaises(self.mod.ContextError):
                self.mod.collect_substitutions(
                    [self.fake_record("2", 2, "C", ("T", "G"))], iter(ref), "tumor", log
                )
            with self.assertRaises(self.mod.ContextError):
                self.mod.collect_substitutions(
                    [self.fake_record("2", 2, "C", ("T",), 0.5, "other")], iter(ref), "tumor", log
                )
            self.mod.parse_vafs("5,10,100")
            with self.assertRaises(self.mod.ContextError):
                self.mod.parse_vafs("0,101")
        finally:
            log.close()

    def test_write_tables_and_main_exit_status(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = pathlib.Path(tmp)
            ctx = tmp / "ctx.tsv"
            counts = tmp / "counts.tsv"
            self.mod.write_tables([("ACG", "T", 0.25), ("CGA", "A", 0.75)], "G", [25, 50, 80], ctx, counts)
            self.assertEqual(ctx.read_text().splitlines()[0], "Triplet\tAlt\tAF\tSample")
            self.assertEqual(
                ctx.read_text().splitlines()[1:], ["ACG\tT\t0.25\tG", "CGA\tA\t0.75\tG"]
            )
            self.assertEqual(
                counts.read_text().splitlines(),
                ["Minimum VAF\tMutation Count", "0.25\t2", "0.5\t1", "0.8\t0"],
            )

            bio = types.ModuleType("Bio")
            seqio = types.SimpleNamespace(
                parse=lambda path, fmt: iter([types.SimpleNamespace(id="2", seq="ACGTACGTAC")])
            )
            bio.SeqIO = seqio
            pysam = types.ModuleType("pysam")

            def run_with(records):
                pysam.VariantFile = lambda path: iter(records)
                old_bio, old_pysam = sys.modules.get("Bio"), sys.modules.get("pysam")
                sys.modules["Bio"] = bio
                sys.modules["pysam"] = pysam
                try:
                    out_ctx, out_counts, log = tmp / "out.ctx", tmp / "out.counts", tmp / "run.log"
                    rc = self.mod.main(
                        [
                            "calls.vcf", "ref.fa", "--sample-alias", "tumor",
                            "--group", "G", "--vafs", "25,50",
                            "--output-context", str(out_ctx),
                            "--output-counts", str(out_counts), "--log", str(log),
                        ]
                    )
                    return rc, out_ctx, out_counts, log
                finally:
                    if old_bio is not None:
                        sys.modules["Bio"] = old_bio
                    else:
                        sys.modules.pop("Bio", None)
                    if old_pysam is not None:
                        sys.modules["pysam"] = old_pysam
                    else:
                        sys.modules.pop("pysam", None)

            rc, out_ctx, out_counts, log = run_with([self.fake_record("2", 2, "C", ("T",), 0.5)])
            self.assertEqual(rc, 0)
            self.assertTrue(out_ctx.exists() and out_counts.exists())
            self.assertEqual(out_counts.read_text().splitlines()[1], "0.25\t1")

            for path in (out_ctx, out_counts):
                if path.exists():
                    path.unlink()
            rc, out_ctx, out_counts, log = run_with([self.fake_record("2", 2, "A", ("T",), 0.5)])
            self.assertEqual(rc, 1)
            self.assertFalse(out_ctx.exists())
            self.assertFalse(out_counts.exists())
            self.assertIn("Missmatching reference base", log.read_text())


class PrimerAndTransformTest(unittest.TestCase):
    def test_build_primer_regions_orientation_and_pairs(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = pathlib.Path(tmp)
            bed = tmp / "primers.bed"
            bed.write_text(
                "chr1\t100\t150\tp1\t60\t+\n"
                "chr1\t200\t250\tp2\t60\t-\n"
                "chr1\t300\t350\tp3\t60\t?\n"
            )
            out, log = tmp / "regions.tsv", tmp / "log.txt"
            proc = subprocess.run(
                [sys.executable, str(ROOT / "scripts" / "build_primer_regions.py"), str(bed),
                 "--output", str(out), "--log", str(log)],
                capture_output=True, text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(
                out.read_text().splitlines(),
                [
                    "chrom\tleft_start\tleft_end\tright_start\tright_end",
                    "chr1\t101\t150\t-1\t-1",
                    "chr1\t-1\t-1\t201\t250",
                ],
            )
            self.assertIn("Invalid strand in row 2", log.read_text())

            bedpe = tmp / "primers.bedpe"
            bedpe.write_text(
                "chr2\t10\t50\tchr2\t30\t60\tr1\t60\t+\t-\n"
                "chr2\t10\t50\tchr3\t30\t60\tr2\t60\t+\t-\n"
            )
            out2, log2 = tmp / "regions2.tsv", tmp / "log2.txt"
            proc = subprocess.run(
                [sys.executable, str(ROOT / "scripts" / "build_primer_regions.py"), str(bedpe),
                 "--output", str(out2), "--log", str(log2)],
                capture_output=True, text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(
                out2.read_text().splitlines(),
                [
                    "chrom\tleft_start\tleft_end\tright_start\tright_end",
                    "chr2\t11\t50\t31\t60",
                ],
            )
            self.assertIn("chr3", log2.read_text())

    def test_transform_gene_regions_is_zero_based(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = pathlib.Path(tmp)
            gtf = tmp / "annotation.gtf"
            gtf.write_text(
                '1\thavana\tgene\t101\t200\t.\t+\t.\tgene_id "ENSG1"; gene_name "A";\n'
                'MT\thavana\tgene\t1\t10\t.\t+\t.\tgene_id "ENSG2"; gene_name "B";\n'
                "1\thavana\texon\t101\t200\t.\t+\t.\tgene_id \"ENSG1\";\n"
            )
            out, log = tmp / "genes.bed", tmp / "log.txt"
            proc = subprocess.run(
                [sys.executable, str(ROOT / "scripts" / "transform_gene_regions.py"), str(gtf),
                 "--output", str(out), "--log", str(log)],
                capture_output=True, text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(out.read_text().splitlines(), ["1\t100\t200\tA"])


class DownloadAndShellFailClosedTest(unittest.TestCase):
    def make_tool(self, tmp, name, body):
        path = tmp / name
        path.write_text("#!/usr/bin/env bash\n" + body)
        path.chmod(0o755)
        return path

    def bwa_reject_tab_script(self):
        return """
for a in "$@"; do
  case "$a" in
    *$'\t'*)
      echo "the read group line contained literal <tab> characters -- replace with escaped tabs: \\t" >&2
      exit 1
      ;;
  esac
done
printf '%s\\n' "$*" >> "$BWA_LOG"
printf 'sam\\n'
"""

    def samtools_stub_script(self):
        return """
out=""
prev=""
for a in "$@"; do
  if [ "$prev" = "-o" ]; then out="$a"; prev=""; continue; fi
  if [ "$a" = "-o" ]; then prev="-o"; fi
done
cat > /dev/null
if [ -n "$out" ]; then printf 'bamdata' > "$out"; else printf 'bamdata'; fi
"""

    def test_all_five_bwa_rules_reject_literal_tabs_after_toml_render(self):
        cases = [
            ("mapping_bwa.oxoflow", "map_reads_bwa", "SRR702070", ["r1.fq", "r2.fq"], "results/mapped/bwa/SRR702070.bam"),
            ("primers.oxoflow", "map_primers", "uniform", ["primers.fa"], "results/primers/uniform_primers.bam"),
            ("primers.oxoflow", "map_primers_paired", "uniform", ["primers1.fa", "primers2.fa"], "results/primers/uniform_primers.bam"),
            ("consensus.oxoflow", "map_consensus_reads_pe", "SRR702070", ["c1.fq", "c2.fq"], "results/consensus/SRR702070.consensus.pe.mapped.bam"),
            ("consensus.oxoflow", "map_consensus_reads_se", "SRR702070", ["c.se.fq"], "results/consensus/SRR702070.consensus.se.mapped.bam"),
        ]
        for module, rule, sample, input_names, output_rel in cases:
            with self.subTest(rule=rule), tempfile.TemporaryDirectory() as tmp_name:
                shell = render_config(
                    toml_shell(module, rule),
                    sample_id=sample,
                )
                self.assertNotIn("\t", shell, f"{rule}: TOML-rendered shell has a literal TAB")
                self.assertIn(f"@RG\\tID:{sample}", shell)
                tmp = pathlib.Path(tmp_name)
                bin_dir = tmp / "bin"
                bin_dir.mkdir()
                (tmp / "logs" / "bwa_mem").mkdir(parents=True)
                self.make_tool(bin_dir, "bwa", self.bwa_reject_tab_script())
                self.make_tool(bin_dir, "samtools", self.samtools_stub_script())
                inputs = []
                for name in input_names:
                    path = tmp / name
                    if name.endswith(".fa"):
                        path.write_text(">p1\nACGTACGTACGTACGTACGTACGTACGTAC\n")
                    else:
                        path.write_text("dummy\n")
                    inputs.append(path)
                rendered = shell.replace("{input[0]}", str(inputs[0]))
                if len(inputs) > 1:
                    rendered = rendered.replace("{input[1]}", str(inputs[1]))
                rendered = rendered.replace("{output}", str(tmp / output_rel))
                rendered = rendered.replace("{log}", str(tmp / "logs" / "bwa_mem" / f"{rule}.log"))
                # make relative output/log parent dirs referenced by the rule shell
                (tmp / "results" / "mapped" / "bwa").mkdir(parents=True, exist_ok=True)
                (tmp / "results" / "primers").mkdir(parents=True, exist_ok=True)
                (tmp / "results" / "consensus").mkdir(parents=True, exist_ok=True)
                blog = tmp / "bwa.log"
                env = dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}", BWA_LOG=str(blog))
                proc = subprocess.run(["bash", "-c", rendered], cwd=str(tmp), env=env, capture_output=True, text=True)
                self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
                log_text = blog.read_text()
                self.assertIn(f"@RG\\tID:{sample}", log_text)
                self.assertNotIn("\t", log_text)
                self.assertNotIn("detector", log_text)
                self.assertTrue((tmp / output_rel).exists())

    def test_arriba_version_probe_matches_real_help_format(self):
        shell = toml_shell("fusion.oxoflow", "arriba")
        self.assertIn("awk '/^Version: / { print $2; exit }'", shell)
        self.assertNotIn("/Arriba |^Version:", shell)
        help_texts = {
            "real": "Arriba gene fusion detector\nUsage: arriba [options]\nVersion: 2.5.0\n",
            "banner_only": "Arriba gene fusion detector\nUsage: arriba [options]\n",
            "bad_version": "Arriba gene fusion detector\nVersion: detector\n",
            "banner_numeric": "Arriba 2.5.0\n",
        }
        for mode, help_text in help_texts.items():
            with self.subTest(mode=mode), tempfile.TemporaryDirectory() as tmp_name:
                tmp = pathlib.Path(tmp_name)
                bin_dir = tmp / "bin"
                bin_dir.mkdir()
                (tmp / "results" / "arriba").mkdir(parents=True)
                help_file = tmp / "arriba_help.txt"
                help_file.write_text(help_text)
                arriba = bin_dir / "arriba"
                arriba.write_text(
                    "#!/usr/bin/env bash\n"
                    "if [ \"$1\" = \"-h\" ]; then\n"
                    "  cat \"$ARRIBA_HELP_FILE\"\n"
                    "  exit 0\n"
                    "fi\n"
                    "printf '%s\\n' \"$*\" >> \"$ARRIBA_LOG\"\n"
                    "out=\"\"; outd=\"\"; prev=\"\"\n"
                    "for a in \"$@\"; do\n"
                    "  if [ \"$prev\" = \"-o\" ]; then out=\"$a\"; prev=\"\"; continue; fi\n"
                    "  if [ \"$prev\" = \"-O\" ]; then outd=\"$a\"; prev=\"\"; continue; fi\n"
                    "  if [ \"$a\" = \"-o\" ]; then prev=\"-o\"; fi\n"
                    "  if [ \"$a\" = \"-O\" ]; then prev=\"-O\"; fi\n"
                    "done\n"
                    "mkdir -p \"$(dirname \"$out\")\" \"$(dirname \"$outd\")\"\n"
                    "printf 'fusion\\n' > \"$out\"; printf 'discarded\\n' > \"$outd\"\n"
                    "exit 0\n"
                )
                arriba.chmod(0o755)
                log = tmp / "arriba.log"
                cp = tmp / "conda"
                rendered = render_config(shell)
                rendered = rendered.replace("{log}", str(tmp / "arriba_rule.log"))
                rendered = rendered.replace("{output[0]}", str(tmp / "results" / "arriba" / "SRR702070.fusions.tsv"))
                rendered = rendered.replace("{output[1]}", str(tmp / "results" / "arriba" / "SRR702070.fusions.discarded.tsv"))
                env = dict(
                    os.environ,
                    PATH=f"{bin_dir}:{os.environ['PATH']}",
                    ARRIBA_LOG=str(log),
                    ARRIBA_HELP_FILE=str(help_file),
                    CONDA_PREFIX=str(cp),
                )
                proc = subprocess.run(["bash", "-c", rendered], cwd=str(tmp), env=env, capture_output=True, text=True)
                if mode == "real":
                    self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
                    log_text = log.read_text()
                    self.assertIn("blacklist_hg38_GRCh38_v2.5.0.tsv.gz", log_text)
                    self.assertIn("known_fusions_hg38_GRCh38_v2.5.0.tsv.gz", log_text)
                    self.assertNotIn("detector", log_text)
                else:
                    self.assertNotEqual(proc.returncode, 0, f"mode {mode} should fail the version probe")
                    self.assertFalse(log.exists(), f"mode {mode} must fail before invoking arriba")

    def test_download_helper_success_failure_and_empty(self):
        helper = ROOT / "scripts" / "download_helpers.sh"
        with tempfile.TemporaryDirectory() as tmp:
            tmp = pathlib.Path(tmp)
            bin_dir = tmp / "bin"
            bin_dir.mkdir()

            # Success writes the payload after curl exits 0.
            self.make_tool(
                bin_dir, "curl",
                'out=""; while [ $# -gt 0 ]; do if [ "$1" = "-o" ]; then out="$2"; shift 2; else shift; fi; done; printf payload > "$out"; exit 0\n',
            )
            out = tmp / "ok.txt"
            env = dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}",
                       BENCH_DOWNLOAD_ATTEMPTS="2", BENCH_DOWNLOAD_RETRY_DELAY="0")
            proc = subprocess.run(
                ["bash", "-c", 'set -euo pipefail; source "$1"; download_retry "$2" https://example.test/x', "_", str(helper), str(out)],
                capture_output=True, text=True, env=env,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(out.read_text(), "payload")

            # Exhausted retries return nonzero and leave no output.
            self.make_tool(bin_dir, "curl", "exit 22\n")
            bad = tmp / "bad.txt"
            proc = subprocess.run(
                ["bash", "-c", 'set -euo pipefail; source "$1"; download_retry "$2" https://example.test/x', "_", str(helper), str(bad)],
                capture_output=True, text=True, env=env,
            )
            self.assertNotEqual(proc.returncode, 0)
            self.assertFalse(bad.exists())
            self.assertIn("retry 1", proc.stderr)

            # curl exit 0 with an empty file is still a failure.
            self.make_tool(
                bin_dir, "curl",
                'out=""; while [ $# -gt 0 ]; do if [ "$1" = "-o" ]; then out="$2"; shift 2; else shift; fi; done; : > "$out"; exit 0\n',
            )
            empty = tmp / "empty.txt"
            proc = subprocess.run(
                ["bash", "-c", 'set -euo pipefail; source "$1"; download_retry "$2" https://example.test/x', "_", str(helper), str(empty)],
                capture_output=True, text=True, env=env,
            )
            self.assertNotEqual(proc.returncode, 0)
            self.assertFalse(empty.exists())

    def test_cadd_variant_type_url_selection(self):
        shell = shell_of("download_cadd_scores_for_vep")
        with tempfile.TemporaryDirectory() as tmp:
            tmp = pathlib.Path(tmp)
            bin_dir = tmp / "bin"
            bin_dir.mkdir()
            self.make_tool(
                bin_dir, "wget",
                'printf "%s\\n" "$*" >> "$WGET_LOG"; printf "1\t2\t3\t4\t5\t6\\n" | gzip -c\n',
            )
            self.make_tool(bin_dir, "bgzip", "cat\n")
            env = dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}")

            for vtype, expected in (
                ("snv", "whole_genome_SNVs.tsv.gz"),
                ("indels", "gnomad.genomes.r4.0.indel.tsv.gz"),
            ):
                out, log, wlog = tmp / f"{vtype}.tsv.gz", tmp / f"{vtype}.log", tmp / f"{vtype}.wget"
                rendered = shell.replace("{config.cadd_variant_type}", vtype)
                rendered = rendered.replace("{config.cadd_build}", "GRCh38")
                rendered = rendered.replace("{config.cadd_version}", "v1.7")
                rendered = rendered.replace("{output}", str(out)).replace("{log}", str(log))
                env["WGET_LOG"] = str(wlog)
                proc = subprocess.run(["bash", "-c", rendered], capture_output=True, text=True, env=env)
                self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
                self.assertIn(expected, wlog.read_text())
                self.assertEqual(out.read_text().strip(), "1\t2\t3\t4\t6")

            out, log, wlog = tmp / "bad.tsv.gz", tmp / "bad.log", tmp / "bad.wget"
            rendered = shell.replace("{config.cadd_variant_type}", "bad")
            rendered = rendered.replace("{config.cadd_build}", "GRCh38")
            rendered = rendered.replace("{config.cadd_version}", "v1.7")
            rendered = rendered.replace("{output}", str(out)).replace("{log}", str(log))
            env["WGET_LOG"] = str(wlog)
            proc = subprocess.run(["bash", "-c", rendered], capture_output=True, text=True, env=env)
            self.assertNotEqual(proc.returncode, 0)
            self.assertFalse(wlog.exists())

    def test_map_primers_short_primer_flags_and_fasta_prefix(self):
        shell = toml_shell("primers.oxoflow", "map_primers")
        with tempfile.TemporaryDirectory() as tmp:
            tmp = pathlib.Path(tmp)
            bin_dir = tmp / "bin"
            bin_dir.mkdir()
            self.make_tool(bin_dir, "bwa", self.bwa_reject_tab_script())
            self.make_tool(bin_dir, "samtools", self.samtools_stub_script())
            env = dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}")

            for primer, expected_flags in (("ACGTACGTAC", ["-T 8", "-k 10"]), ("A" * 40, [])):
                fa = tmp / "primers.fa"
                fa.write_text(f">p1\n{primer}\n>p2\n{primer}\n")
                out, log, blog = tmp / "primers.bam", tmp / "primers.log", tmp / "bwa.log"
                if blog.exists():
                    blog.unlink()
                rendered = shell.replace("{input[0]}", str(fa)).replace("{output}", str(out)).replace("{log}", str(log))
                env["BWA_LOG"] = str(blog)
                proc = subprocess.run(["bash", "-c", rendered], cwd=str(ROOT), capture_output=True, text=True, env=env)
                self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
                log_text = blog.read_text()
                self.assertIn("resources/genome.dna.homo_sapiens.GRCh38.111.fasta", log_text)
                self.assertIn("-L 100", log_text)
                for flag in expected_flags:
                    self.assertIn(flag, log_text)
                if not expected_flags:
                    self.assertNotIn("-T ", log_text)
                    self.assertNotIn("-k ", log_text)

    def test_delly_download_rule_fails_closed_and_copies_local(self):
        shell = shell_of("download_delly_excluded_regions")
        self.assertEqual(
            shell.count("download_retry "),
            1,
            "delly download must make exactly one pinned-URL attempt (no fallback)",
        )
        self.assertIn(
            "raw.githubusercontent.com/dellytools/delly/c985b9fc51de8dcd058cc053c564b5de9fe912a6/"
            "excludeTemplates/human.hg38.excl.tsv",
            shell,
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp = pathlib.Path(tmp)
            bin_dir = tmp / "bin"
            bin_dir.mkdir()
            self.make_tool(bin_dir, "curl", "exit 22\n")
            self.make_tool(bin_dir, "sleep", "exit 0\n")
            out, log = tmp / "delly.bed", tmp / "delly.log"
            rendered = render_config(shell)
            rendered = rendered.replace("{output}", str(out)).replace("{log}", str(log))
            env = dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}")
            proc = subprocess.run(["bash", "-c", rendered], cwd=str(ROOT), capture_output=True, text=True, env=env)
            self.assertNotEqual(proc.returncode, 0)
            self.assertFalse(out.exists())
            self.assertIn("delly_excluded_regions", log.read_text())

            local = tmp / "local.tsv"
            local.write_text("chr1\t0\t10\n")
            rendered = render_config(shell, delly_excluded_regions=str(local))
            rendered = rendered.replace("{output}", str(out)).replace("{log}", str(log))
            proc = subprocess.run(["bash", "-c", rendered], cwd=str(ROOT), capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
            self.assertEqual(out.read_text(), "chr1\t0\t10\n")

    def test_maf_shell_does_not_mask_converter_failure(self):
        shell = shell_of("group_vcf_to_maf_variants")
        with tempfile.TemporaryDirectory() as tmp:
            tmp = pathlib.Path(tmp)
            bin_dir = tmp / "bin"
            bin_dir.mkdir()
            vcf = tmp / "in.vcf"
            fasta = tmp / "ref.fa"
            vcf.write_text("dummy\n")
            fasta.write_text("dummy\n")
            out, log = tmp / "out.maf", tmp / "maf.log"
            rendered = (
                shell.replace("{input[0]}", str(vcf))
                .replace("{input[1]}", str(fasta))
                .replace("{output}", str(out))
                .replace("{log}", str(log))
            )
            self.make_tool(bin_dir, "vcf2maf.pl", 'echo "converter failed" >&2; exit 7\n')
            env = dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}")
            proc = subprocess.run(["bash", "-c", rendered], capture_output=True, text=True, env=env)
            self.assertNotEqual(proc.returncode, 0)

            self.make_tool(
                bin_dir, "vcf2maf.pl",
                'out=""; while [ $# -gt 0 ]; do if [ "$1" = "--output-maf" ]; then out="$2"; shift 2; else shift; fi; done; printf "Hugo_Symbol\\nMSH6\\n" > "$out"; echo "WARNING: No genotype column for NORMAL in VCF!" >&2; exit 0\n',
            )
            proc = subprocess.run(["bash", "-c", rendered], capture_output=True, text=True, env=env)
            self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
            self.assertIn("MSH6", out.read_text())

    def test_determine_coding_regions_fails_on_empty_match(self):
        shell = shell_of("determine_coding_regions")
        with tempfile.TemporaryDirectory() as tmp:
            tmp = pathlib.Path(tmp)
            gtf = tmp / "annotation.gtf"
            gtf.write_text(
                '1\thavana\texon\t1\t10\t.\t+\t.\tgene_biotype "lncRNA"; transcript_biotype "lncRNA";\n'
            )
            out, log = tmp / "coding.bed.gz", tmp / "coding.log"
            rendered = shell.replace("{input}", str(gtf)).replace("{output}", str(out)).replace("{log}", str(log))
            proc = subprocess.run(["bash", "-c", rendered], capture_output=True, text=True)
            self.assertNotEqual(proc.returncode, 0)

            gtf.write_text(
                '1\thavana\texon\t1\t10\t.\t+\t.\tgene_biotype "protein_coding"; transcript_biotype "protein_coding";\n'
            )
            proc = subprocess.run(["bash", "-c", rendered], capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
            self.assertTrue(out.exists())


if __name__ == "__main__":
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(AnnotationFilterTest)
    loader = unittest.defaultTestLoader
    suite = unittest.TestSuite(
        [
            loader.loadTestsFromTestCase(AnnotationFilterTest),
            loader.loadTestsFromTestCase(TableAndSortingTest),
            loader.loadTestsFromTestCase(MutationalContextTest),
            loader.loadTestsFromTestCase(PrimerAndTransformTest),
            loader.loadTestsFromTestCase(DownloadAndShellFailClosedTest),
        ]
    )
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    sys.exit(0 if result.wasSuccessful() else 1)
