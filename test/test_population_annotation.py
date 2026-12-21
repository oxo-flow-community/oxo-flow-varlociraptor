#!/usr/bin/env python3
"""Executed branch test for the population_db_activate report annotation.

Minimal deterministic fixture: a tiny indexed population VCF.gz created with
pysam (standing in for the cleaned population BCF; bcftools is not required)
and an in-process/rule-shell parquet I/O stub backed by pickle because pyarrow
is not installed on the local audit host.  The script logic, the PopulationDb
class, and the rendered rule shell are the real repository code.

Assertions:
  * process_call_tables_population passes --population-db and annotates
    `sample:AF` pairs (2-decimal formatting, comma-joined) into `population`;
  * the default rule (no --population-db) emits no population column;
  * rows whose ALT or position is absent from the population DB get NaN;
  * rerun overwrites a stale declared output cleanly;
  * a missing/invalid population DB fails before writing the output;
  * the rule shell wiring (inputs, gate, flag) matches the contract.
"""

import importlib.util
import json
import os
import pathlib
import pickle
import shutil
import site as site_module
import subprocess
import sys
import tempfile
import unittest
import warnings

ROOT = pathlib.Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "scripts" / "process-call-tables.py"
CHECKER = ROOT / "test" / "check_audit_contracts.py"

POP_VCF_LINES = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=100000>
##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tpopA\tpopB
chr1\t100\t.\tA\tG\t.\tPASS\t.\tAF\t0.25\t0.5
chr1\t300\t.\tC\tT\t.\tPASS\t.\tAF\t0.0\t0.125
"""


def load_module_path(path, name):
    spec = importlib.util.spec_from_file_location(name, str(path))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


try:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        import pandas as pd
        import pysam
    HAVE_DEPS = True
except Exception:  # pragma: no cover - optional local toolchain
    HAVE_DEPS = False


def make_population_db(tmp):
    """Write a tiny indexed population fixture (VCF.gz + .tbi via pysam)."""
    vcf = tmp / "population.vcf"
    vcf.write_text(POP_VCF_LINES)
    gz = tmp / "population.vcf.gz"
    pysam.tabix_compress(str(vcf), str(gz), force=True)
    pysam.tabix_index(str(gz), preset="vcf", force=True)
    return gz


def make_calls_frame():
    """Three calls: matching record, unmatched ALT, unmatched position.

    vembrane table POS (1-based) is compared by upstream PopulationDb with
    pysam VariantRecord.pos; VCF POS 100 -> 100, VCF POS 300 -> 300.
    """
    return pd.DataFrame(
        {
            "chromosome": ["chr1", "chr1", "chr1"],
            "position": [100, 100, 200],
            "reference allele": ["A", "A", "C"],
            "alternative allele": ["G", "T", "T"],
            "clinical significance": [["benign"], ["pathogenic"], ["uncertain_significance"]],
            "consequence": [["missense_variant"], ["stop_gained"], ["synonymous_variant"]],
            "protein alteration (short)": [["p.Ala1Gly"], ["p.Arg2Ter"], ["p.Gly3Gly"]],
            "impact": ["HIGH", "HIGH", "MODERATE"],
            "revel": [0.9, 0.5, 0.1],
            "canonical": [True, True, True],
            "mane_plus_clinical": [None, None, None],
            "gene": ["GENE1", "GENE1", "GENE2"],
            "symbol": ["SYM1", "SYM1", "SYM2"],
            "hgvsp": ["p.Ala1Gly", "p.Arg2Ter", "p.Gly3Gly"],
            "hgvsc": ["c.2C>G", "c.4C>T", "c.9T>C"],
            "hgvsg": ["chr1:g.100A>G", "chr1:g.100A>T", "chr1:g.200C>T"],
            "tumor: allele frequency": [0.4, 0.2, 0.6],
            "tumor: allele frequency distribution": [
                ["0.4", "0.6"], ["0.2", "0.8"], ["0.6", "0.4"]
            ],
            "tumor: read depth": [100, 80, 60],
            "tumor: observations": ["0,1", "0,1", "0,1"],
            "prob: absent": [0.99, 0.99, 0.99],
            "prob: artifact": [0.90, 0.80, 0.99],
            "max population frequency": [0.01, 0.02, 0.03],
            "exon": ["1/5", "2/5", "1/3"],
            "feature": ["ENST1", "ENST1", "ENST2"],
            "swissprot": ["P1", "P1", "P2"],
            "id": ["rs1", "rs2", "rs3"],
            "end position": [100, 100, 200],
        }
    )


class PopulationAnnotationTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not HAVE_DEPS:
            raise unittest.SkipTest("pandas/pysam unavailable")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            cls.script = load_module_path(SCRIPT, "pct_pop")
        cls._orig_read = pd.read_parquet
        cls._orig_to = pd.DataFrame.to_parquet

    def setUp(self):
        cls = type(self)

        def fake_read_parquet(path, *args, **kwargs):
            with open(path, "rb") as handle:
                return pickle.load(handle)

        def fake_to_parquet(frame, path, *args, **kwargs):
            with open(path, "wb") as handle:
                pickle.dump(frame, handle)

        pd.read_parquet = fake_read_parquet
        pd.DataFrame.to_parquet = fake_to_parquet
        self.tmp = pathlib.Path(tempfile.mkdtemp(prefix="pop-annot-"))

    def tearDown(self):
        pd.read_parquet = type(self)._orig_read
        pd.DataFrame.to_parquet = type(self)._orig_to
        shutil.rmtree(self.tmp, ignore_errors=True)

    def write_calls(self):
        calls = self.tmp / "calls.parquet"
        with open(calls, "wb") as handle:
            pickle.dump(make_calls_frame(), handle)
        return calls

    def run_main(self, argv):
        saved_stderr = sys.stderr
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                self.script.main(argv)
        finally:
            try:
                sys.stderr.close()
            except Exception:
                pass
            sys.stderr = saved_stderr

    def sorting_arg(self):
        return json.dumps(["binned max vaf", "impact", "revel"])

    def test_population_column_values_alt_match_and_unmatched(self):
        pop = make_population_db(self.tmp)
        calls = self.write_calls()
        out, log = self.tmp / "out.parquet", self.tmp / "run.log"
        self.run_main([
            str(calls), "--population-db", str(pop), "--output", str(out),
            "--sorting", self.sorting_arg(), "--log", str(log),
        ])
        with open(out, "rb") as handle:
            frame = pickle.load(handle)
        self.assertIn("population", frame.columns)
        by_alt = {
            row["alternative allele"] + ":" + str(row["position"]): row["population"]
            for _, row in frame.iterrows()
        }
        # popA 0.25 / popB 0.50 -> 2-decimal upstream formatting; zero-AF
        # population samples are dropped by annotate_row.
        self.assertEqual(by_alt["G:100"], "popA:0.25,popB:0.50")
        # Same position, ALT not in the population DB.
        self.assertTrue(pd.isna(by_alt["T:100"]))
        # Position with no population record.
        self.assertTrue(pd.isna(by_alt["T:200"]))
        # Two-allele vartype / impact sort still works on the annotated frame.
        self.assertEqual(list(frame["alternative allele"])[:2], ["G", "T"])
        self.assertEqual(frame.iloc[0]["vartype"], "snv")

    def test_zero_af_population_sample_dropped_but_other_kept(self):
        pop = make_population_db(self.tmp)
        calls = self.write_calls()
        frame = make_calls_frame()
        # Point the third call at the VCF POS 300 record: alt T exists,
        # popA AF 0.0 is skipped, popB 0.125 -> 0.12.
        frame.loc[2, "position"] = 300
        frame.loc[2, "alternative allele"] = "T"
        frame.loc[2, "reference allele"] = "C"
        with open(calls, "wb") as handle:
            pickle.dump(frame, handle)
        out, log = self.tmp / "out2.parquet", self.tmp / "run2.log"
        self.run_main([
            str(calls), "--population-db", str(pop), "--output", str(out),
            "--sorting", self.sorting_arg(), "--log", str(log),
        ])
        with open(out, "rb") as handle:
            result = pickle.load(handle)
        row = result[result["position"] == 300].iloc[0]
        self.assertEqual(row["population"], "popB:0.12")

    def test_default_no_population_flag_has_no_population_column(self):
        calls = self.write_calls()
        out, log = self.tmp / "default.parquet", self.tmp / "default.log"
        self.run_main([
            str(calls), "--output", str(out),
            "--sorting", self.sorting_arg(), "--log", str(log),
        ])
        with open(out, "rb") as handle:
            frame = pickle.load(handle)
        self.assertNotIn("population", frame.columns)

    def test_rerun_overwrites_stale_output(self):
        pop = make_population_db(self.tmp)
        calls = self.write_calls()
        out, log = self.tmp / "rerun.parquet", self.tmp / "rerun.log"
        out.write_bytes(b"stale-not-a-parquet")
        for _ in range(2):
            self.run_main([
                str(calls), "--population-db", str(pop), "--output", str(out),
                "--sorting", self.sorting_arg(), "--log", str(log),
            ])
            with open(out, "rb") as handle:
                frame = pickle.load(handle)
            self.assertIn("population", frame.columns)
            self.assertEqual(
                frame[frame["alternative allele"] == "G"].iloc[0]["population"],
                "popA:0.25,popB:0.50",
            )

    def test_missing_population_db_fails_before_writing_output(self):
        calls = self.write_calls()
        out, log = self.tmp / "fail.parquet", self.tmp / "fail.log"
        with self.assertRaises(Exception):
            self.run_main([
                str(calls), "--population-db", str(self.tmp / "missing.vcf.gz"),
                "--output", str(out), "--sorting", self.sorting_arg(), "--log", str(log),
            ])
        self.assertFalse(out.exists())

    def test_rule_shell_executes_with_population_db(self):
        """Execute the real rule shell (rendered) through a python shim whose
        sitecustomize backs parquet with pickle."""
        checker = load_module_path(CHECKER, "check_contracts_pop")
        rules = checker.load_rules(ROOT)
        _, block = rules["process_call_tables_population"]
        self.assertIn("config.population_db_activate", checker.field(block, "when"))
        self.assertIn("results/population_db.cleaned.bcf", block)
        self.assertIn("results/population_db.cleaned.bcf.csi", block)
        shell = checker.shell_of(block)
        self.assertIn("--population-db {input[1]}", shell)
        self.assertIn("process-call-tables.py", shell)

        # Minimal fake cwd with the relative paths the rendered shell uses.
        scripts = self.tmp / "scripts"
        scripts.mkdir()
        shutil.copy2(SCRIPT, scripts / "process-call-tables.py")
        (self.tmp / "results" / "tables" / "SRR702070_group").mkdir(parents=True)
        (self.tmp / "results" / "tables" / "SRR702070_group" / "SRR702070_group.some_id.variants.fdr-controlled.parquet").write_bytes(
            pickle.dumps(make_calls_frame())
        )
        pop = make_population_db(self.tmp / "results")
        cleaned = self.tmp / "results" / "population_db.cleaned.bcf"
        shutil.copy2(pop, cleaned)
        shutil.copy2(str(pop) + ".tbi", str(cleaned) + ".csi")
        (self.tmp / "logs" / "process_call_tables").mkdir(parents=True)
        site = self.tmp / "site"
        site.mkdir()
        (site / "sitecustomize.py").write_text(
            "import pickle\n"
            "import warnings\n"
            "warnings.filterwarnings('ignore')\n"
            "import pandas as pd\n"
            "def _read(path, *a, **k):\n"
            "    with open(path, 'rb') as f:\n"
            "        return pickle.load(f)\n"
            "def _write(self, path, *a, **k):\n"
            "    with open(path, 'wb') as f:\n"
            "        pickle.dump(self, f)\n"
            "pd.read_parquet = _read\n"
            "pd.DataFrame.to_parquet = _write\n"
        )
        bin_dir = self.tmp / "bin"
        bin_dir.mkdir()
        py = bin_dir / "python"
        py.write_text(f"#!/bin/sh\nexec \"{sys.executable}\" \"$@\"\n")
        py.chmod(0o755)
        rendered = (
            shell.replace("{input[0]}", "results/tables/SRR702070_group/SRR702070_group.some_id.variants.fdr-controlled.parquet")
            .replace("{input[1]}", "results/population_db.cleaned.bcf")
            .replace("{output}", "results/tables/SRR702070_group/SRR702070_group.some_id.variants.postprocessed.fdr-controlled.parquet")
            .replace("{log}", "logs/process_call_tables/SRR702070_group.some_id.log")
        )
        env = dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}", PYTHONPATH=str(site))
        # Keep the subprocess on the same pandas install as this process:
        # under `python3 -I` the user site is disabled (conda pandas), while
        # a plain subprocess would pick up ~/.local pandas and pickle frames
        # with an incompatible dtype layout.
        if not site_module.ENABLE_USER_SITE:
            env["PYTHONNOUSERSITE"] = "1"
        else:
            env.pop("PYTHONNOUSERSITE", None)
        proc = subprocess.run(["bash", "-c", rendered], cwd=str(self.tmp), env=env,
                              capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        out = self.tmp / "results" / "tables" / "SRR702070_group" / "SRR702070_group.some_id.variants.postprocessed.fdr-controlled.parquet"
        self.assertTrue(out.exists())
        with open(out, "rb") as handle:
            frame = pickle.load(handle)
        self.assertEqual(
            frame[frame["alternative allele"] == "G"].iloc[0]["population"],
            "popA:0.25,popB:0.50",
        )


if __name__ == "__main__":
    if not HAVE_DEPS:
        print("skip: pandas/pysam not installed; population annotation runtime test not run")
        sys.exit(0)
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(PopulationAnnotationTest)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    sys.exit(0 if result.wasSuccessful() else 1)
