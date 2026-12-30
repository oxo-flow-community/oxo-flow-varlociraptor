#!/usr/bin/env python3
"""Executed rendered-shell tests for the hardened gated/secondary rules.

Every test renders the real rule shell from the TOML modules (config, input,
output and log placeholders resolved exactly as a rule run would see them),
executes it with `bash` in an isolated work directory, and drives the tools
through deterministic stubs (test/gated_shell_stub.py).  The stubs derive
numeric/content outputs from tiny fixtures, so assertions check real values
(row counts, VCF positions, index rows, depths, primer counts, sort `-T`
paths, flags) rather than only exit codes.

For all 38 previously non-strict rules this module covers:
  * success with numeric/content assertions and stale-output replacement,
  * STUB_FAIL (tool exits nonzero) and STUB_EMPTY (fake-green empty output),
  * scratch cleanup (TMPDIR scratch root empty after success and failure),
  * targeted malformed-input / header-magic / output-input collision checks.

Additional tests execute the strict hazard-shell fixes (arriba probe, STAR
marker validation, consensus merge overwrite, primer sort scratch, testcase
marker, MAF staging, metadata, fastqc/multiqc, sort staging, varlociraptor
call staging, ...).  The existing test_audit_fixes.py / test_sample_parameterization.py
also execute map_primers, render_scenario, arriba version probing, MAF and
CADD shells against the updated implementations.

This is a rendered-shell + stub execution, not a live tool/bench run.
"""
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

try:
    import tomllib
except ModuleNotFoundError:  # pragma: no cover
    tomllib = None

ROOT = pathlib.Path(__file__).resolve().parent.parent
STUB_SOURCE = (ROOT / "test" / "gated_shell_stub.py").read_text()
STUB_TOOLS = [
    "bcftools", "samtools", "bwa", "vembrane", "fgbio", "rust-script",
    "somalier", "python", "varlociraptor", "fastqc", "multiqc", "arriba",
    "STAR", "rbt", "gatk", "vcf2maf.pl", "annotate_exon_numbers.sh",
    "convert_fusions_to_vcf.sh", "bamToBed",
]

MODULES = [
    "fusion.oxoflow", "consensus.oxoflow", "primers.oxoflow",
    "population.oxoflow", "testcase.oxoflow", "table.oxoflow",
    "maf.oxoflow", "mapping_bwa.oxoflow", "metadata.oxoflow",
    "plugins.oxoflow", "qc.oxoflow", "calling.oxoflow",
]

BASELINE_NONSTRICT = [
    ("fusion.oxoflow", "annotate_exons"),
    ("fusion.oxoflow", "convert_fusions"),
    ("fusion.oxoflow", "bcf_index_arriba_candidates"),
    ("fusion.oxoflow", "bcftools_concat_candidates"),
    ("consensus.oxoflow", "bam_index_consensus"),
    ("primers.oxoflow", "assign_primers"),
    ("primers.oxoflow", "filter_primerless_reads"),
    ("primers.oxoflow", "bam_index_trimmed"),
    ("population.oxoflow", "clean_population_db"),
    ("population.oxoflow", "gather_annotated_calls"),
    ("population.oxoflow", "annotated_index"),
    ("population.oxoflow", "bcf_index_cleaned_db"),
    ("population.oxoflow", "bcf_index_population_filtered"),
    ("population.oxoflow", "population_db_update"),
    ("testcase.oxoflow", "gather_observations_freebayes"),
    ("testcase.oxoflow", "gather_observations_delly"),
    ("table.oxoflow", "vembrane_table"),
    ("table.oxoflow", "vembrane_table_fusions"),
    ("maf.oxoflow", "group_bcf_to_vcf_variants"),
    ("maf.oxoflow", "group_bcf_to_vcf_fusions"),
    ("mapping_bwa.oxoflow", "bwa_index"),
    ("qc.oxoflow", "samtools_idxstats"),
    ("qc.oxoflow", "samtools_stats"),
    ("qc.oxoflow", "somalier_find_sites"),
    ("qc.oxoflow", "somalier_extract"),
    ("qc.oxoflow", "somalier_groups"),
    ("qc.oxoflow", "somalier_relate"),
    ("qc.oxoflow", "plot_putative_sample_swaps"),
    ("calling.oxoflow", "varlociraptor_alignment_properties"),
    ("calling.oxoflow", "varlociraptor_preprocess_freebayes"),
    ("calling.oxoflow", "varlociraptor_preprocess_freebayes_atomized"),
    ("calling.oxoflow", "varlociraptor_preprocess_delly"),
    ("calling.oxoflow", "bcf_index_freebayes"),
    ("calling.oxoflow", "bcf_index_delly"),
    ("calling.oxoflow", "bcftools_concat"),
    ("calling.oxoflow", "varlociraptor_preprocess_arriba"),
    ("calling.oxoflow", "bcf_index_arriba"),
    ("calling.oxoflow", "bcftools_concat_fusions"),
]

VCF = (
    "##fileformat=VCFv4.2\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSRR702070_group\ttumor\tother\n"
    "chr1\t42\t.\tA\tT\t99\tPASS\tAC=3\tGT\t0/1\t0/0\t0/1\n"
    "chr1\t77\t.\tC\tG\t50\tPASS\tAC=5\tGT\t0/1\t0/1\t0/0\n"
)
VCF_SITES = VCF.replace("##fileformat=VCFv4.2\n", "##fileformat=VCFv4.2\n##site_count=5\n")
FASTA = ">chr1\nACGTACGTACGT\n"
PRIMER_FASTA = ">p1\nACGTACGTAC\n>p2\nACGTACGTAC\n"
FAI = "chr1\t12\t6\t12\t13\n"
GTF = (
    'chr1\tsrc\texon\t10\t20\t.\t+\t.\tgene_id "g1";\n'
    'chr1\tsrc\texon\t30\t40\t.\t+\t.\tgene_id "g1";\n'
    'chr1\tsrc\texon\t50\t60\t.\t+\t.\tgene_id "g2";\n'
)
BAM = (
    "@HD\tVN:1.6\n"
    "read1\tmean_depth=17\tidxstats_depth=17\tstats_reads=23\textract_depth=11\tra:Z:1\n"
    "read2\tma:Z:1\n"
    "read3\tra:Z:1\n"
    "read4\tplain\n"
    "read5\tplain\n"
)
BAI = "BAI\n"
INDEX_SIDE = "length=12\n"
FUSIONS_TSV = "fusion_id\tgene1\tgene2\nF1\tA\tB\nF2\tC\tD\n"
ANNOTATED_TSV = "fusion_id\tgene1\tgene2\texon_count\nF1\tA\tB\t3\nF2\tC\tD\t3\n"
PRIMER_REGIONS = "p1\tchr1\t10\np2\tchr1\t20\n"
PAIRS = "pair\trelatedness=0.93\n"
GROUPS = "SRR702070_group\tSRR702070\n"
BED_ROWS = (
    "@HD\tVN:1.6\n"
    "bed_line chr1 10 20 p1\n"
    "bed_line chr1 30 40 p2\n"
    "bed_line chr1 50 60 p3\n"
)
FASTQ = "@read1\nACGT\n+\nIIII\nreads=17\n"
SENTINEL = "STALE_OUTPUT_SENTINEL\n"


def fixture_content(rel):
    rel = str(rel)
    name = os.path.basename(rel)
    if rel.startswith("scripts/") or "/scripts/" in rel:
        return "# stub input script\n"
    if "variation.noiupac" in rel or "sites.vcf" in rel:
        return VCF_SITES
    if rel.startswith("test/fixtures/raw/"):
        return FASTQ
    if name.endswith((".fasta", ".fa", ".fna")):
        if "primer" in rel.lower():
            return PRIMER_FASTA
        return FASTA
    if name.endswith(".fai"):
        return FAI
    if name.endswith((".amb", ".ann", ".bwt", ".pac", ".sa")):
        return INDEX_SIDE
    if name.endswith(".gtf"):
        return GTF
    if name.endswith(".bam"):
        return BAM
    if name.endswith(".bai"):
        return BAI
    if name.endswith(".somalier"):
        return "SOMALIER\tsample=SRR702070\tdepth=11\trelatedness=0.93\n"
    if name.endswith(".json"):
        return '{"mean_depth": 17}\n'
    if name.endswith((".yaml", ".yml")):
        return "event: test\n"
    if name.endswith((".bcf", ".vcf", ".vcf.gz")):
        return VCF
    if name.endswith("fusions.annotated.tsv") or name.endswith(".annotated.tsv"):
        return ANNOTATED_TSV
    if name.endswith("fusions.tsv"):
        return FUSIONS_TSV
    if name.endswith("primer_regions.tsv"):
        return PRIMER_REGIONS
    if name.endswith(".pairs.tsv"):
        return PAIRS
    if name.endswith("groups.txt"):
        return GROUPS
    if name.endswith(".tsv"):
        return "id\tvalue\nrow1\t1\nrow2\t2\n"
    if name.endswith((".bed", ".bedpe")):
        return "chr1\t10\t20\tp1\t60\t+\n"
    return "fixture\n"


def render_template(tpl, cfg):
    return re.sub(
        r"\{config\.([A-Za-z0-9_]+)\}",
        lambda m: str(cfg.get(m.group(1), "")),
        str(tpl),
    )


def data_rows(path):
    return [
        ln for ln in pathlib.Path(path).read_text().splitlines()
        if ln.strip() and not ln.startswith("#") and not ln.startswith("@")
    ]


def vcf_data_rows(path):
    return [
        ln for ln in pathlib.Path(path).read_text().splitlines()
        if ln.strip() and not ln.startswith("#")
    ]


class RunResult:
    def __init__(self, proc, work, scratch, log, outputs, inputs, argvlog):
        self.proc = proc
        self.work = work
        self.scratch = scratch
        self.log = log
        self.outputs = outputs
        self.inputs = inputs
        self.argvlog = argvlog

    def text(self, idx=0):
        return self.outputs[idx].read_text()

    def output_texts(self):
        return [p.read_text() if p.exists() else "" for p in self.outputs]


class Harness:
    def __init__(self):
        self._td = tempfile.TemporaryDirectory(prefix="gated-shells-")
        self.root = pathlib.Path(self._td.name)
        self.bin = self.root / "bin"
        self.bin.mkdir()
        for tool in STUB_TOOLS:
            p = self.bin / tool
            p.write_text(STUB_SOURCE)
            p.chmod(0o755)
        main = tomllib.loads((ROOT / "main.oxoflow").read_text())
        self.base_cfg = main["config"]
        self.rules = {}
        for module in MODULES:
            data = tomllib.loads((ROOT / "modules" / module).read_text())
            for rule in data.get("rules", []):
                self.rules[(module, rule["name"])] = rule
        self.counter = 0

    def close(self):
        self._td.cleanup()

    def render(self, rule, cfg, work):
        inputs = [render_template(p, cfg) for p in rule.get("input", [])]
        outputs = [render_template(p, cfg) for p in rule.get("output", [])]
        log = render_template(rule.get("log", ""), cfg)
        sh = render_template(rule["shell"], cfg)
        for i, p in enumerate(inputs):
            sh = sh.replace(f"{{input[{i}]}}", p)
        for i, p in enumerate(outputs):
            sh = sh.replace(f"{{output[{i}]}}", p)
        sh = sh.replace("{input}", " ".join(inputs))
        sh = sh.replace("{output}", " ".join(outputs))
        sh = sh.replace("{log}", log)
        leftover = re.findall(r"\{(?:config\.|input|output|log)[^}]*\}", sh)
        if leftover:
            raise AssertionError(f"unrendered placeholders in {rule['name']}: {leftover}")
        return sh, inputs, outputs, log

    def run(
        self,
        module,
        rule_name,
        cfg_overrides=None,
        stale=True,
        env_extra=None,
        input_overrides=None,
        setup=None,
        tmpdir_env=True,
    ):
        self.counter += 1
        work = self.root / f"case{self.counter}"
        scratch = self.root / f"scratch{self.counter}"
        work.mkdir()
        scratch.mkdir()
        cfg = dict(self.base_cfg)
        cfg.update(cfg_overrides or {})
        rule = self.rules[(module, rule_name)]
        sh, inputs, outputs, log = self.render(rule, cfg, work)
        input_paths = [work / p for p in inputs if p]
        output_paths = [work / p for p in outputs if p]
        if log:
            (work / log).parent.mkdir(parents=True, exist_ok=True)
        if setup:
            setup(work, cfg, scratch)
        if rule_name == "clean_population_db":
            db_path = work / str(cfg.get("population_db_path", ""))
            if str(cfg.get("population_db_path", "")) and not db_path.exists():
                db_path.parent.mkdir(parents=True, exist_ok=True)
                db_path.write_text(VCF)
        input_overrides = input_overrides or {}
        for idx, rel in enumerate(inputs):
            if not rel:
                continue
            path = work / rel
            if path.exists():
                continue
            path.parent.mkdir(parents=True, exist_ok=True)
            content = input_overrides.get(idx, fixture_content(rel))
            path.write_text(content)
        input_abs = {p.resolve() for p in input_paths if p.exists()}
        if stale:
            for rel, path in zip(outputs, output_paths):
                if not rel or path.resolve() in input_abs:
                    continue
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(SENTINEL)
        env = dict(os.environ)
        env["PATH"] = f"{self.bin}:{env.get('PATH', '')}"
        env["CONDA_PREFIX"] = str(work / "conda")
        env["OXO_SAMPLE_ID"] = str(cfg.get("sample_id", ""))
        env["OXO_GROUP_NAME"] = str(cfg.get("group_name", ""))
        env["OXO_SAMPLE_ALIAS"] = str(cfg.get("sample_alias", ""))
        env["OXO_SAMPLE_PLATFORM"] = str(cfg.get("sample_platform", ""))
        env["OXO_SAMPLE_PURITY"] = str(cfg.get("sample_purity", ""))
        env["OXO_UMI_READ"] = str(cfg.get("umi_read", ""))
        env["OXO_DATATYPE"] = str(cfg.get("datatype", ""))
        env["OXO_CALLING"] = str(cfg.get("calling", ""))
        env["OXO_POPULATION_DB_ALIAS"] = str(cfg.get("population_db_alias", ""))
        env["OXO_SCENARIO_FILE"] = str(cfg.get("scenario_file", ""))
        env["STUB_ARGV_LOG"] = str(work / "argv.log")
        if tmpdir_env:
            env["TMPDIR"] = str(scratch)
            env.pop("STUB_FAIL", None)
            env.pop("STUB_EMPTY", None)
            env.pop("STUB_MALFORMED", None)
        if env_extra:
            env.update(env_extra)
        script = work / "run.sh"
        script.write_text("#!/usr/bin/env bash\n" + sh)
        proc = subprocess.run(
            ["bash", str(script)],
            cwd=str(work),
            env=env,
            capture_output=True,
            text=True,
            timeout=30,
        )
        argv_path = work / "argv.log"
        argvlog = argv_path.read_text() if argv_path.exists() else ""
        return RunResult(
            proc, work, scratch, (work / log) if log else None,
            output_paths, input_paths, argvlog,
        )

    def assert_clean(self, tc, res, label=""):
        tc.assertEqual(
            list(res.scratch.iterdir()), [],
            f"{label}: scratch not cleaned: {list(res.scratch.iterdir())}",
        )


class GatedShellTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if tomllib is None:
            raise unittest.SkipTest("tomllib unavailable (need Python >= 3.11)")
        cls.h = Harness()

    @classmethod
    def tearDownClass(cls):
        cls.h.close()

    # -- assertions for the 38 formerly non-strict shells -------------------
    def check_rule_success(self, module, rule, res, cfg):
        self.assertEqual(res.proc.returncode, 0, f"{module}::{rule}\n{res.proc.stdout}\n{res.proc.stderr}")
        self.h.assert_clean(self, res, rule)
        for p in res.outputs:
            self.assertTrue(p.exists(), f"{rule}: missing output {p}")
            self.assertGreater(p.stat().st_size, 0, f"{rule}: empty output {p}")
            self.assertNotIn(SENTINEL, p.read_text(), f"{rule}: stale output not replaced in {p}")
        if res.log:
            self.assertTrue(res.log.exists(), f"{rule}: log missing")
        key = rule
        t = res.text
        if key == "annotate_exons":
            txt = t(0)
            self.assertIn("fusion_id\tgene1\tgene2\texon_count", txt)
            self.assertIn("F1\tA\tB\t3", txt)
            self.assertEqual(len(data_rows(res.outputs[0])), 3)
        elif key == "convert_fusions":
            txt = t(0)
            self.assertIn("##fileformat=VCFv4.2", txt)
            rows = vcf_data_rows(res.outputs[0])
            self.assertEqual(len(rows), 2)
            self.assertTrue(rows[0].startswith("chr1\t42\t"))
        elif key in ("bcf_index_arriba_candidates", "annotated_index",
                     "bcf_index_cleaned_db", "bcf_index_population_filtered",
                     "bcf_index_freebayes", "bcf_index_delly", "bcf_index_arriba"):
            self.assertIn("CSI\trows=2\tfirst_pos=42", t(0))
        elif key in ("bcftools_concat_candidates", "gather_annotated_calls",
                     "gather_observations_freebayes", "gather_observations_delly",
                     "bcftools_concat_fusions"):
            txt = t(0)
            self.assertIn("##fileformat=VCFv4.2", txt)
            rows = vcf_data_rows(res.outputs[0])
            self.assertEqual(len(rows), 2)
            self.assertTrue(rows[0].startswith("chr1\t42\t"))
        elif key == "bam_index_consensus":
            self.assertIn("BAI\tinput=SRR702070.bam\trows=5", t(0))
        elif key == "assign_primers":
            self.assertIn("ASSIGNED\treads=5\tprimers=2", t(0))
            self.assertIn("METRIC\tprimers=2\treads=5", t(1))
        elif key == "filter_primerless_reads":
            self.assertIn("PRIMERS\tcount=3", t(0))
            self.assertIn("PRIMERLESS\tcount=2", t(1))
        elif key == "bam_index_trimmed":
            self.assertIn("BAI\tinput=SRR702070.trimmed.bam\trows=5", t(0))
        elif key == "clean_population_db":
            txt = t(0)
            self.assertIn("##fileformat=VCFv4.2", txt)
            self.assertNotIn("SRR702070_group", txt)
            self.assertIn("\tother", txt)
            self.assertIn("\ttumor", txt)
            self.assertEqual(len(vcf_data_rows(res.outputs[0])), 2)
        elif key == "population_db_update":
            txt = t(0)
            self.assertIn("##fileformat=VCFv4.2", txt)
            self.assertEqual(len(vcf_data_rows(res.outputs[0])), 4)
        elif key == "vembrane_table":
            txt = t(0)
            self.assertIn("PAR1\ncols=35\nexprs=35\nrows=2\nfirst_pos=42\n", txt)
        elif key == "vembrane_table_fusions":
            txt = t(0)
            self.assertIn("PAR1\ncols=24\nexprs=24\nrows=2\nfirst_pos=42\n", txt)
        elif key in ("group_bcf_to_vcf_variants", "group_bcf_to_vcf_fusions"):
            txt = t(0)
            self.assertIn("##fileformat=VCFv4.2", txt)
            rows = vcf_data_rows(res.outputs[0])
            self.assertEqual(len(rows), 2)
            self.assertTrue(rows[0].startswith("chr1\t42\t"))
        elif key == "bwa_index":
            for p in res.outputs:
                self.assertEqual(p.read_text().strip(), "length=12")
        elif key == "samtools_idxstats":
            self.assertIn("chr1\t1000\t17\t3", t(0))
        elif key == "samtools_stats":
            self.assertIn("SN\traw total sequences:\t23", t(0))
        elif key == "somalier_find_sites":
            self.assertIn("##site_count=5", t(0))
        elif key == "somalier_extract":
            self.assertIn("SOMALIER\tsample=SRR702070\tdepth=11", t(0))
        elif key == "somalier_groups":
            self.assertIn("GROUP\tSRR702070_group\tSAMPLE\tSRR702070\tALIAS\ttumor", t(0))
        elif key == "somalier_relate":
            self.assertIn("SAMPLES\tcount=1", t(0))
            self.assertIn("PAIRS\trelatedness=0.93", t(1))
            self.assertIn("relatedness=0.93", t(2))
        elif key == "plot_putative_sample_swaps":
            self.assertIn("graph relatedness=0.93", t(0))
            self.assertIn("heatmap relatedness=0.93", t(1))
        elif key == "varlociraptor_alignment_properties":
            parsed = json.loads(t(0))
            self.assertEqual(parsed["mean_depth"], 17)
        elif key == "varlociraptor_preprocess_freebayes":
            self.assertIn("rows=2\tpos=42\tmax_depth=200\tatomic=0", t(0))
        elif key == "varlociraptor_preprocess_freebayes_atomized":
            self.assertIn("rows=2\tpos=42\tmax_depth=200\tatomic=1", t(0))
        elif key == "varlociraptor_preprocess_delly":
            self.assertIn("rows=2\tpos=42\tmax_depth=200\tatomic=0", t(0))
        elif key == "varlociraptor_preprocess_arriba":
            self.assertIn(
                "rows=2\tpos=42\tmax_depth=200\tatomic=0\t"
                "propagate=GENE_NAME,GENE_ID,EXON_NUMBER",
                t(0),
            )
        elif key == "bcftools_concat":
            self.assertIn("##fileformat=VCFv4.2", t(0))
            self.assertEqual(len(vcf_data_rows(res.outputs[0])), 4)
        else:
            self.fail(f"no success assertion for {module}::{rule}")

    def test_all_38_nonstrict_success_rerun_cleanup(self):
        self.assertEqual(len(BASELINE_NONSTRICT), 38)
        for module, rule in BASELINE_NONSTRICT:
            with self.subTest(rule=f"{module}::{rule}"):
                res = self.h.run(module, rule, stale=True)
                self.check_rule_success(module, rule, res, self.h.base_cfg)
                # Rerun with stale output again to prove deterministic replacement.
                res2 = self.h.run(module, rule, stale=True)
                self.check_rule_success(module, rule, res2, self.h.base_cfg)

    def test_all_38_nonstrict_failure_and_empty_injection(self):
        for module, rule in BASELINE_NONSTRICT:
            for mode, env_extra in (
                ("STUB_FAIL", {"STUB_FAIL": "1"}),
                ("STUB_EMPTY", {"STUB_EMPTY": "1"}),
            ):
                with self.subTest(rule=f"{module}::{rule}", mode=mode):
                    res = self.h.run(module, rule, stale=True, env_extra=env_extra)
                    self.assertNotEqual(
                        res.proc.returncode, 0,
                        f"{rule} should fail under {mode}\nstdout={res.proc.stdout}\nstderr={res.proc.stderr}",
                    )
                    self.h.assert_clean(self, res, f"{rule} {mode}")
                    for p in res.outputs:
                        self.assertFalse(
                            p.exists(),
                            f"{rule} {mode}: output published despite failure: {p}",
                        )

    def test_targeted_malformed_header_magic_collision(self):
        # Malformed table output (no PAR1 magic) must fail closed.
        res = self.h.run("table.oxoflow", "vembrane_table", env_extra={"STUB_MALFORMED": "1"})
        self.assertNotEqual(res.proc.returncode, 0)
        self.assertFalse(res.outputs[0].exists())
        self.h.assert_clean(self, res, "table malformed")

        # Malformed bcftools view VCF (missing ##fileformat) must fail closed.
        for rule in ("group_bcf_to_vcf_variants", "group_bcf_to_vcf_fusions"):
            res = self.h.run("maf.oxoflow", rule, env_extra={"STUB_MALFORMED": "1"})
            self.assertNotEqual(res.proc.returncode, 0)
            self.assertFalse(res.outputs[0].exists(), rule)
            self.h.assert_clean(self, res, f"{rule} malformed")

        # Malformed converter output (non-VCF header) must fail closed.
        res = self.h.run("fusion.oxoflow", "convert_fusions", env_extra={"STUB_MALFORMED": "1"})
        self.assertNotEqual(res.proc.returncode, 0)
        self.assertFalse(res.outputs[0].exists())
        self.h.assert_clean(self, res, "convert_fusions malformed")

        # Malformed reference FASTA must fail bwa_index.
        idx = next(
            i for i, p in enumerate(self.h.rules[("mapping_bwa.oxoflow", "bwa_index")]["input"])
        )
        res = self.h.run(
            "mapping_bwa.oxoflow", "bwa_index",
            input_overrides={idx: "NOT A FASTA\n"},
        )
        self.assertNotEqual(res.proc.returncode, 0)
        for p in res.outputs:
            if p.exists():
                self.assertEqual(p.stat().st_size, 0, f"bwa_index published content on malformed input: {p}")
        self.h.assert_clean(self, res, "bwa malformed")

        # Empty population database config input must fail clean_population_db.
        res = self.h.run(
            "population.oxoflow", "clean_population_db",
            setup=lambda work, cfg, scratch: (
                (work / cfg["population_db_path"]).parent.mkdir(parents=True, exist_ok=True),
                (work / cfg["population_db_path"]).write_text(""),
            ),
        )
        self.assertNotEqual(res.proc.returncode, 0)
        self.assertFalse(res.outputs[0].exists())
        self.h.assert_clean(self, res, "clean empty input")

        # Candidate with no variant rows is malformed for preprocess.
        rule = self.h.rules[("calling.oxoflow", "varlociraptor_preprocess_freebayes")]
        cand_idx = next(i for i, p in enumerate(rule["input"]) if ".0.bcf" in p and "candidate-calls" in p)
        res = self.h.run(
            "calling.oxoflow", "varlociraptor_preprocess_freebayes",
            input_overrides={cand_idx: "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\n"},
        )
        self.assertNotEqual(res.proc.returncode, 0)
        self.assertFalse(res.outputs[0].exists())
        self.h.assert_clean(self, res, "preprocess malformed candidates")

        # somalier_groups requires metadata envvars from --samples-from-env.
        res = self.h.run(
            "qc.oxoflow", "somalier_groups",
            env_extra={"OXO_SAMPLE_ID": ""},
        )
        self.assertNotEqual(res.proc.returncode, 0)
        self.assertFalse(res.outputs[0].exists())
        self.h.assert_clean(self, res, "somalier_groups missing env")

        # Output/input collision refused before deleting or truncating input.
        clean_db = "resources/population_db.variants.bcf"
        res = self.h.run(
            "population.oxoflow", "clean_population_db",
            cfg_overrides={"population_db_path": "results/population_db.cleaned.bcf"},
            stale=False,
        )
        self.assertNotEqual(res.proc.returncode, 0)
        self.assertIn("refusing to overwrite input", res.log.read_text() if res.log else "")
        # input at that path (now same as output) must be preserved by guard
        res2 = self.h.run(
            "population.oxoflow", "population_db_update",
            cfg_overrides={"population_db_path": "results/population_db.cleaned.bcf"},
            stale=False,
        )
        self.assertNotEqual(res2.proc.returncode, 0)
        self.assertTrue(res2.outputs[0].exists())
        self.assertIn("##fileformat=VCFv4.2", res2.outputs[0].read_text())

        # Also collision for population_db_update: config path == input[0].
        res3 = self.h.run(
            "population.oxoflow", "population_db_update",
            cfg_overrides={"population_db_path": "results/population_db.cleaned.bcf"},
            stale=False,
        )
        self.assertNotEqual(res3.proc.returncode, 0)
        self.assertIn("##fileformat=VCFv4.2", res3.inputs[0].read_text())

    # -- strict hazard-shell executions -------------------------------------
    def test_strict_arriba_probe_success_failure_empty(self):
        cfg = {"fusion_activate": True}
        res = self.h.run("fusion.oxoflow", "arriba", cfg_overrides=cfg, stale=True)
        self.assertEqual(res.proc.returncode, 0, res.proc.stderr)
        self.assertIn("fusion_id\tgene1\tgene2", res.text(0))
        self.assertIn("low_entropy", res.text(1))
        self.assertNotIn(SENTINEL, res.text(0))
        self.h.assert_clean(self, res, "arriba")
        for mode in ({"STUB_FAIL": "1"}, {"STUB_EMPTY": "1"}):
            r = self.h.run("fusion.oxoflow", "arriba", cfg_overrides=cfg, env_extra=mode)
            self.assertNotEqual(r.proc.returncode, 0)
            for p in r.outputs:
                if p.exists():
                    self.assertEqual(p.stat().st_size, 0)
            self.h.assert_clean(self, r, f"arriba {mode}")

        # `arriba -h` probe failure branch (not the main command): must stop
        # before the main arriba call, emit the intended diagnostic, and
        # leave no outputs (stale outputs are cleared at rule start).
        r = self.h.run(
            "fusion.oxoflow", "arriba", cfg_overrides=cfg,
            env_extra={"STUB_HELP_FAIL": "1"}, stale=True,
        )
        self.assertNotEqual(r.proc.returncode, 0)
        self.assertIn("arriba -h failed", r.proc.stderr)
        self.assertIn("arriba -h", r.argvlog)
        self.assertNotIn("arriba -x", r.argvlog)
        for p in r.outputs:
            self.assertFalse(p.exists(), f"arriba help-probe failure left output: {p}")
        self.h.assert_clean(self, r, "arriba help probe failure")

        # Non-numeric Version line must fail the version validation branch
        # before invoking the main command.
        r = self.h.run(
            "fusion.oxoflow", "arriba", cfg_overrides=cfg,
            env_extra={"STUB_BAD_VERSION": "1"}, stale=True,
        )
        self.assertNotEqual(r.proc.returncode, 0)
        self.assertIn("could not determine Arriba version", r.proc.stderr)
        self.assertNotIn("arriba -x", r.argvlog)
        for p in r.outputs:
            self.assertFalse(p.exists(), f"arriba bad-version failure left output: {p}")
        self.h.assert_clean(self, r, "arriba bad version")

    def test_strict_star_index_and_align(self):
        def seed_stale_star(work, cfg, scratch):
            star_dir = work / "resources" / "star_genome"
            star_dir.mkdir(parents=True, exist_ok=True)
            (star_dir / "Genome").write_text("STALE_GENOME\n")
            (star_dir / "SA").write_text("STALE_SA\n")
            (star_dir / "stale-only.txt").write_text("STALE_RUN\n")

        res = self.h.run("fusion.oxoflow", "star_index", stale=True, setup=seed_stale_star)
        self.assertEqual(res.proc.returncode, 0, res.proc.stderr)
        self.assertTrue(res.outputs[0].exists())
        star_dir = res.work / "resources" / "star_genome"
        self.assertIn("GENOME\tbases=12", (star_dir / "Genome").read_text())
        self.assertNotIn("STALE_GENOME", (star_dir / "Genome").read_text())
        self.assertIn("SA\tbases=12", (star_dir / "SA").read_text())
        self.assertTrue((star_dir / "SAindex").is_file())
        self.assertTrue((star_dir / "genomeParameters.txt").is_file())
        self.assertFalse((star_dir / "stale-only.txt").exists(), "stale STAR file survived rerun")
        self.h.assert_clean(self, res, "star_index")
        # Rerun with stale Genome/SA present and STUB_EMPTY (tool exits 0 but
        # writes nothing): the directory must be cleared first, so no stale
        # file can satisfy validation and the marker is never touched.
        r = self.h.run(
            "fusion.oxoflow", "star_index",
            env_extra={"STUB_EMPTY": "1"}, stale=True, setup=seed_stale_star,
        )
        self.assertNotEqual(r.proc.returncode, 0)
        self.assertFalse(r.outputs[0].exists(), "STAR marker must not be touched without freshly generated index")
        self.assertFalse(
            (r.work / "resources" / "star_genome" / "Genome").exists(),
            "stale Genome survived failed rerun",
        )
        self.h.assert_clean(self, r, "star_index empty")
        # PARTIAL writes only Genome: required SA/SAindex/genomeParameters
        # validation must still fail closed without touching the marker.
        r = self.h.run(
            "fusion.oxoflow", "star_index",
            env_extra={"STUB_PARTIAL": "1"}, stale=True, setup=seed_stale_star,
        )
        self.assertNotEqual(r.proc.returncode, 0)
        self.assertFalse(r.outputs[0].exists())
        self.assertIn("missing required index file", r.proc.stderr)
        self.h.assert_clean(self, r, "star_index partial")

        res = self.h.run("fusion.oxoflow", "star_align", stale=True)
        self.assertEqual(res.proc.returncode, 0, res.proc.stderr)
        self.assertIn("STAR_ALIGN\treads=2", res.text(0))
        self.assertIn("GENE\tcount=3", res.text(1))
        self.h.assert_clean(self, res, "star_align")
        r = self.h.run("fusion.oxoflow", "star_align", env_extra={"STUB_EMPTY": "1"})
        self.assertNotEqual(r.proc.returncode, 0)
        self.h.assert_clean(self, r, "star_align empty")

    def test_strict_consensus_calc_map_sort_recal(self):
        for rule in ("calc_consensus_reads", "calc_consensus_reads_primers"):
            res = self.h.run("consensus.oxoflow", rule, stale=True)
            self.assertEqual(res.proc.returncode, 0, f"{rule}: {res.proc.stderr}")
            for p in res.outputs:
                self.assertTrue(p.exists(), f"{rule}: missing {p}")
                self.assertNotIn(SENTINEL, p.read_text(), rule)
            self.assertIn("fragments=5", res.text(0))
            self.assertIn("fragments=5", res.text(1))
            self.assertIn("fragments=5", res.text(2))
            self.assertIn("RBT\tinput=SRR702070", res.text(3))
            self.assertIn("fragments=5", res.text(3))
            self.h.assert_clean(self, res, rule)
            r = self.h.run("consensus.oxoflow", rule, env_extra={"STUB_FAIL": "1"})
            self.assertNotEqual(r.proc.returncode, 0)
            for p in r.outputs:
                self.assertFalse(p.exists(), f"{rule}: output left after failure {p}")
            self.h.assert_clean(self, r, f"{rule} fail")

        for rule in ("map_consensus_reads_pe", "map_consensus_reads_se"):
            res = self.h.run("consensus.oxoflow", rule, stale=True)
            self.assertEqual(res.proc.returncode, 0, f"{rule}: {res.proc.stderr}")
            self.assertIn("rows=2", res.text(0))
            self.assertIn("bwa mem -t 8 -C -R", res.argvlog)
            self.assertIn("samtools sort --threads 7 -T " + str(res.scratch), res.argvlog)
            self.assertNotIn(SENTINEL, res.text(0))
            self.h.assert_clean(self, res, rule)
            r = self.h.run("consensus.oxoflow", rule, env_extra={"STUB_EMPTY": "1"})
            self.assertNotEqual(r.proc.returncode, 0)
            self.assertFalse(r.outputs[0].exists())
            self.h.assert_clean(self, r, f"{rule} empty")

        res = self.h.run("consensus.oxoflow", "sort_consensus_reads", stale=True)
        self.assertEqual(res.proc.returncode, 0, res.proc.stderr)
        self.assertIn("#SORT prefix=" + str(res.scratch), res.text(0))
        self.assertIn("rows=5", res.text(0))
        self.assertIn("samtools sort --threads 15", res.argvlog)
        self.assertNotIn(SENTINEL, res.text(0))
        self.h.assert_clean(self, res, "sort_consensus")
        r = self.h.run("consensus.oxoflow", "sort_consensus_reads", env_extra={"STUB_EMPTY": "1"})
        self.assertNotEqual(r.proc.returncode, 0)
        self.assertFalse(r.outputs[0].exists())
        self.h.assert_clean(self, r, "sort_consensus empty")

        res = self.h.run("consensus.oxoflow", "recalibrate_base_qualities_consensus", stale=True)
        self.assertEqual(res.proc.returncode, 0, res.proc.stderr)
        self.assertIn("mode=BaseRecalibratorSpark", res.text(0))
        self.assertNotIn(SENTINEL, res.text(0))
        self.h.assert_clean(self, res, "consensus recal")
        r = self.h.run(
            "consensus.oxoflow", "recalibrate_base_qualities_consensus",
            env_extra={"STUB_EMPTY": "1"},
        )
        self.assertNotEqual(r.proc.returncode, 0)
        self.assertFalse(r.outputs[0].exists())
        self.h.assert_clean(self, r, "consensus recal empty")

        res = self.h.run("consensus.oxoflow", "apply_bqsr_consensus", stale=True)
        self.assertEqual(res.proc.returncode, 0, res.proc.stderr)
        self.assertIn("mode=ApplyBQSR", res.text(0))
        self.assertIn("BAI\tmode=ApplyBQSR", res.text(1))
        self.assertNotIn(SENTINEL, res.text(0))
        self.assertNotIn(SENTINEL, res.text(1))
        self.h.assert_clean(self, res, "consensus apply")
        for mode in (
            {"STUB_FAIL": "1"},
            {"STUB_EMPTY": "1"},
            {"STUB_NO_BAI": "1"},
            {"STUB_EMPTY_BAI": "1"},
        ):
            r = self.h.run("consensus.oxoflow", "apply_bqsr_consensus", env_extra=mode)
            self.assertNotEqual(r.proc.returncode, 0, f"apply_bqsr_consensus {mode} should fail")
            for p in r.outputs:
                self.assertFalse(p.exists(), f"apply_bqsr_consensus {mode}: output left {p}")
            self.h.assert_clean(self, r, f"consensus apply {mode}")

    def test_strict_merge_consensus_primer_sort_scratch(self):
        res = self.h.run("consensus.oxoflow", "merge_consensus_reads", stale=True)
        self.assertEqual(res.proc.returncode, 0, res.proc.stderr)
        self.assertIn("merged_inputs=3", res.text(0))
        self.assertIn("rows=15", res.text(0))
        self.assertIn("samtools merge --threads 7", res.argvlog)
        self.assertNotIn(SENTINEL, res.text(0))
        self.h.assert_clean(self, res, "merge consensus")
        for mode in ({"STUB_FAIL": "1"}, {"STUB_EMPTY": "1"}):
            r = self.h.run("consensus.oxoflow", "merge_consensus_reads", env_extra=mode)
            self.assertNotEqual(r.proc.returncode, 0)
            self.assertFalse(r.outputs[0].exists())
            self.h.assert_clean(self, r, f"merge {mode}")

        for rule, expected_first in (
            ("primer_to_bed", "chr1\t10\t20\tp1\t60\t+"),
            ("primer_to_bed_paired", "chr1\t10\t20\tp1\t0\t+\t-"),
        ):
            res = self.h.run(
                "primers.oxoflow", rule,
                input_overrides={0: BED_ROWS},
                stale=True,
            )
            self.assertEqual(res.proc.returncode, 0, res.proc.stderr)
            lines = res.text(0).splitlines()
            self.assertEqual(len(lines), 3, rule)
            self.assertEqual(lines[0], expected_first, rule)
            self.assertEqual(lines[1].split("\t")[1:4], ["30", "40", "p2"], rule)
            self.assertIn("-T " + str(res.scratch) + "/oxo-", res.argvlog, rule)
            self.h.assert_clean(self, res, rule)
            r = self.h.run(
                "primers.oxoflow", rule,
                input_overrides={0: BED_ROWS},
                env_extra={"STUB_EMPTY": "1"},
            )
            self.assertNotEqual(r.proc.returncode, 0)
            self.assertFalse(r.outputs[0].exists())
            self.h.assert_clean(self, r, f"{rule} empty")

    def test_strict_primer_filter_and_regions(self):
        for rule, expected_filter in (
            ("filter_unmapped_primers", "filter=4"),
            ("filter_unmapped_primers_paired", "filter=12"),
        ):
            res = self.h.run("primers.oxoflow", rule, stale=True)
            self.assertEqual(res.proc.returncode, 0, f"{rule}: {res.proc.stderr}")
            self.assertIn("BAM\trows=5\t" + expected_filter, res.text(0))
            self.assertNotIn(SENTINEL, res.text(0))
            self.h.assert_clean(self, res, rule)
            r = self.h.run("primers.oxoflow", rule, env_extra={"STUB_EMPTY": "1"})
            self.assertNotEqual(r.proc.returncode, 0)
            self.assertFalse(r.outputs[0].exists())
            self.h.assert_clean(self, r, f"{rule} empty")

        for rule in ("build_primer_regions", "build_primer_regions_paired"):
            res = self.h.run("primers.oxoflow", rule, stale=True)
            self.assertEqual(res.proc.returncode, 0, f"{rule}: {res.proc.stderr}")
            txt = res.text(0)
            self.assertIn("primer\tstart\tend", txt)
            self.assertIn("1 rows", txt)
            self.assertNotIn(SENTINEL, txt)
            self.h.assert_clean(self, res, rule)
            r = self.h.run("primers.oxoflow", rule, env_extra={"STUB_EMPTY": "1"})
            self.assertNotEqual(r.proc.returncode, 0)
            self.assertFalse(r.outputs[0].exists())
            self.h.assert_clean(self, r, f"{rule} empty")

    def test_strict_trim_primers_branches(self):
        res = self.h.run("primers.oxoflow", "trim_primers", stale=True)
        self.assertEqual(res.proc.returncode, 0, res.proc.stderr)
        self.assertIn("first_of_pair=1", res.text(0))
        self.assertIn("reads=5", res.text(0))
        self.h.assert_clean(self, res, "trim single")
        res2 = self.h.run(
            "primers.oxoflow", "trim_primers",
            cfg_overrides={"primers_fa2": "test/fixtures/primers_fa2.fa"},
            stale=True,
        )
        self.assertEqual(res2.proc.returncode, 0, res2.proc.stderr)
        self.assertIn("first_of_pair=0", res2.text(0))
        self.h.assert_clean(self, res2, "trim paired")
        for mode in ({"STUB_FAIL": "1"}, {"STUB_EMPTY": "1"}):
            r = self.h.run("primers.oxoflow", "trim_primers", env_extra=mode)
            self.assertNotEqual(r.proc.returncode, 0)
            self.assertFalse(r.outputs[0].exists())
            self.h.assert_clean(self, r, f"trim {mode}")

    def test_strict_map_reads_bwa(self):
        cfg = {"bwa_align_activate": True}
        res = self.h.run("mapping_bwa.oxoflow", "map_reads_bwa", cfg_overrides=cfg, stale=True)
        self.assertEqual(res.proc.returncode, 0, res.proc.stderr)
        self.assertIn("BAM\trows=2\tfilter=none", res.text(0))
        self.assertIn("ID:SRR702070", res.argvlog)
        self.assertIn("PL:ILLUMINA", res.argvlog)
        self.assertIn("bwa mem -t 8", res.argvlog)
        self.h.assert_clean(self, res, "map_reads_bwa")
        for mode in ({"STUB_FAIL": "1"}, {"STUB_EMPTY": "1"}):
            r = self.h.run("mapping_bwa.oxoflow", "map_reads_bwa", cfg_overrides=cfg, env_extra=mode)
            self.assertNotEqual(r.proc.returncode, 0)
            self.assertFalse(r.outputs[0].exists())
            self.h.assert_clean(self, r, f"map_reads_bwa {mode}")

    def test_bwa_index_failure_cleans_partial_outputs(self):
        res = self.h.run(
            "mapping_bwa.oxoflow", "bwa_index", stale=True,
            env_extra={"STUB_PARTIAL_FAIL": "1"},
        )
        self.assertNotEqual(res.proc.returncode, 0)
        for p in res.outputs:
            self.assertFalse(p.exists(), f"bwa_index partial failure left output: {p}")
        self.assertIn("bwa index failed; removed partial outputs", res.log.read_text())
        self.h.assert_clean(self, res, "bwa_index partial failure")

    def test_strict_population_filter_variants(self):
        res = self.h.run("population.oxoflow", "population_filter_variants", stale=True)
        self.assertEqual(res.proc.returncode, 0, res.proc.stderr)
        txt = res.text(0)
        self.assertIn("##fileformat=VCFv4.2", txt)
        self.assertIn("tumor", txt)
        self.assertNotIn("other", txt)
        self.assertEqual(len(vcf_data_rows(res.outputs[0])), 2)
        self.assertIn("varlociraptor filter-calls control-fdr", res.argvlog)
        self.assertIn("--fdr 0.05", res.argvlog)
        self.h.assert_clean(self, res, "population_filter")
        r = self.h.run("population.oxoflow", "population_filter_variants", env_extra={"STUB_EMPTY": "1"})
        self.assertNotEqual(r.proc.returncode, 0)
        self.assertFalse(r.outputs[0].exists())
        self.h.assert_clean(self, r, "population_filter empty")

    def test_strict_maf_group_vcf_to_maf(self):
        for rule in ("group_vcf_to_maf_variants", "group_vcf_to_maf_fusions"):
            res = self.h.run("maf.oxoflow", rule, stale=True)
            self.assertEqual(res.proc.returncode, 0, res.proc.stderr)
            self.assertIn("Hugo_Symbol", res.text(0))
            self.assertIn("MSH6", res.text(0))
            self.assertNotIn(SENTINEL, res.text(0))
            self.h.assert_clean(self, res, rule)
            for mode in ({"STUB_FAIL": "1"}, {"STUB_EMPTY": "1"}):
                r = self.h.run("maf.oxoflow", rule, env_extra=mode)
                self.assertNotEqual(r.proc.returncode, 0)
                self.assertFalse(r.outputs[0].exists())
                self.h.assert_clean(self, r, f"{rule} {mode}")

    def test_strict_testcase_markers_and_fake_green(self):
        cfg = {"testcase_activate": True, "testcase_locus": "chr1:42"}
        expected = ("testcase.yaml", "candidates.vcf", "ref.fa", "scenario.yaml", "tumor.bam")

        def seed_stale(rule_name):
            def setup(work, cfg, scratch):
                caller = "freebayes" if rule_name.endswith("freebayes") else "delly"
                d = work / "results" / "testcases" / cfg["group_name"] / caller / cfg["testcase_locus"]
                d.mkdir(parents=True, exist_ok=True)
                (d / "stale-from-previous-run.txt").write_text("STALE_DIR_CONTENT\n")
                (d / "testcase.yaml").write_text("STALE_TESTCASE\n")
            return setup

        for rule in ("testcase_freebayes", "testcase_delly"):
            res = self.h.run(
                "testcase.oxoflow", rule, cfg_overrides=cfg,
                stale=True, setup=seed_stale(rule),
            )
            self.assertEqual(res.proc.returncode, 0, res.proc.stderr)
            self.assertTrue(res.outputs[0].exists())
            testcase_dir = res.outputs[0].parent
            self.assertFalse(
                (testcase_dir / "stale-from-previous-run.txt").exists(),
                f"{rule}: stale non-marker file survived rerun",
            )
            for name in expected:
                p = testcase_dir / name
                self.assertTrue(p.is_file(), f"{rule}: missing expected testcase file {name}")
                self.assertGreater(p.stat().st_size, 0, f"{rule}: empty expected file {name}")
                self.assertNotIn(SENTINEL, p.read_text(), f"{rule}: sentinel in {name}")
            self.assertIn("locus=chr1:42", (testcase_dir / "testcase.yaml").read_text())
            self.assertNotIn("STALE_TESTCASE", (testcase_dir / "testcase.yaml").read_text())
            self.assertTrue((testcase_dir / "candidates.vcf").read_text().startswith("##fileformat=VCFv4.2"))
            self.assertTrue((testcase_dir / "ref.fa").read_text().startswith(">"))
            self.assertIn("event: test", (testcase_dir / "scenario.yaml").read_text())
            self.assertIn("BAM", (testcase_dir / "tumor.bam").read_text())
            self.h.assert_clean(self, res, rule)

            # Rerun with stale directory contents present and STUB_EMPTY (tool
            # exits 0 but writes nothing): clearing the directory at rule start
            # must make the post-run check fail and never touch the marker.
            r = self.h.run(
                "testcase.oxoflow", rule, cfg_overrides=cfg,
                env_extra={"STUB_EMPTY": "1"}, stale=True, setup=seed_stale(rule),
            )
            self.assertNotEqual(r.proc.returncode, 0, rule)
            self.assertFalse(r.outputs[0].exists(), rule)
            stale_dir = r.outputs[0].parent
            self.assertFalse(
                (stale_dir / "stale-from-previous-run.txt").exists(),
                f"{rule}: stale directory file survived STUB_EMPTY rerun",
            )
            self.assertFalse(
                (stale_dir / "testcase.yaml").exists(),
                f"{rule}: stale testcase.yaml survived STUB_EMPTY rerun",
            )
            self.h.assert_clean(self, r, f"{rule} fake-green")

            # Partial output (only testcase.yaml) must fail expected-file and
            # VCF-header validation closed, removing the partial directory.
            r = self.h.run(
                "testcase.oxoflow", rule, cfg_overrides=cfg,
                env_extra={"STUB_PARTIAL": "1"}, stale=True, setup=seed_stale(rule),
            )
            self.assertNotEqual(r.proc.returncode, 0, rule)
            self.assertFalse(r.outputs[0].exists(), rule)
            self.assertFalse((r.outputs[0].parent / "testcase.yaml").exists(), rule)
            self.h.assert_clean(self, r, f"{rule} partial")

    def test_strict_metadata_validate(self):
        def link_scripts(work, cfg, scratch):
            os.symlink(str(ROOT / "scripts"), str(work / "scripts"))

        res = self.h.run("metadata.oxoflow", "validate_metadata", setup=link_scripts, stale=True)
        self.assertEqual(res.proc.returncode, 0, res.proc.stderr)
        parsed = json.loads(res.text(0))
        self.assertEqual(parsed.get("sample_id"), "SRR702070")
        self.assertNotIn(SENTINEL, res.text(0))
        self.h.assert_clean(self, res, "metadata")
        r = self.h.run(
            "metadata.oxoflow", "validate_metadata", setup=link_scripts,
            env_extra={"OXO_SAMPLE_ID": "bad id"}, stale=True,
        )
        self.assertNotEqual(r.proc.returncode, 0)
        self.assertFalse(r.outputs[0].exists())
        self.h.assert_clean(self, r, "metadata invalid")

    def test_strict_fastqc_and_multiqc(self):
        for rule, suffix in (("fastqc_r1", "_1"), ("fastqc_r2", "_2")):
            res = self.h.run("qc.oxoflow", rule, stale=True)
            self.assertEqual(res.proc.returncode, 0, res.proc.stderr)
            self.assertIn(f"base=SRR702070{suffix}", res.text(0))
            self.assertIn("reads=17", res.text(0))
            self.assertIn("reads=17", res.text(1))
            self.assertNotIn(SENTINEL, res.text(0))
            self.h.assert_clean(self, res, rule)
            r = self.h.run("qc.oxoflow", rule, env_extra={"STUB_EMPTY": "1"})
            self.assertNotEqual(r.proc.returncode, 0)
            self.assertFalse(r.outputs[0].exists())
            self.h.assert_clean(self, r, f"{rule} empty")

        res = self.h.run("qc.oxoflow", "multiqc", stale=True)
        self.assertEqual(res.proc.returncode, 0, res.proc.stderr)
        self.assertIn("MULTIQC\tinputs=4", res.text(0))
        self.assertIn("filename=SRR702070_group", res.text(0))
        self.assertNotIn(SENTINEL, res.text(0))
        self.assertIn("multiqc --force ", res.argvlog)
        self.h.assert_clean(self, res, "multiqc")
        r = self.h.run("qc.oxoflow", "multiqc", env_extra={"STUB_EMPTY": "1"})
        self.assertNotEqual(r.proc.returncode, 0)
        self.assertFalse(r.outputs[0].exists())
        self.h.assert_clean(self, r, "multiqc empty")

    def test_strict_sort_and_varlociraptor_call_staging(self):
        sort_rules = [
            ("fusion.oxoflow", "sort_arriba_calls"),
            ("calling.oxoflow", "sort_calls_freebayes"),
            ("calling.oxoflow", "sort_calls_delly"),
            ("calling.oxoflow", "sort_calls_arriba"),
        ]
        for module, rule in sort_rules:
            res = self.h.run(module, rule, stale=True)
            self.assertEqual(res.proc.returncode, 0, f"{rule}: {res.proc.stderr}")
            self.assertIn("##fileformat=VCFv4.2", res.text(0))
            self.assertEqual(len(vcf_data_rows(res.outputs[0])), 2)
            self.assertIn("--temp-dir " + str(res.scratch), res.argvlog)
            self.assertNotIn(SENTINEL, res.text(0))
            self.h.assert_clean(self, res, rule)
            r = self.h.run(module, rule, env_extra={"STUB_EMPTY": "1"})
            self.assertNotEqual(r.proc.returncode, 0)
            self.assertFalse(r.outputs[0].exists())
            self.h.assert_clean(self, r, f"{rule} empty")

        for rule, prop in (
            ("varlociraptor_call_freebayes", ""),
            ("varlociraptor_call_delly", ""),
            ("varlociraptor_call_arriba", "GENE_NAME,GENE_ID,EXON_NUMBER"),
        ):
            res = self.h.run("calling.oxoflow", rule, stale=True)
            self.assertEqual(res.proc.returncode, 0, f"{rule}: {res.proc.stderr}")
            self.assertIn("CALL\tobs=tumor=results/observations/", res.text(0))
            if prop:
                self.assertIn(f"propagate={prop}", res.text(0))
            self.assertNotIn(SENTINEL, res.text(0))
            self.h.assert_clean(self, res, rule)
            r = self.h.run("calling.oxoflow", rule, env_extra={"STUB_EMPTY": "1"}, stale=True)
            self.assertNotEqual(r.proc.returncode, 0)
            self.assertFalse(r.outputs[0].exists())
            self.h.assert_clean(self, r, f"{rule} empty")


if __name__ == "__main__":
    unittest.main(verbosity=2)
