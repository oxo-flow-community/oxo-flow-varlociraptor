#!/usr/bin/env python3
"""Sample/group parameterization tests (executed, offline).

Verifies that the configured sample metadata drives every rule path, shell,
scenario and report entry:
  * default config renders the shipped default sample/group paths;
  * a full override (new sample_id/group_name/alias/platform/purity plus all
    gated branches) moves every command away from the default literals;
  * render_scenario.py renders the default scenario byte-identically, honours
    sample_alias/sample_purity, copies a custom scenario_file, and rejects an
    invalid purity;
  * report_variables.py substitutes the datavzrd metadata tokens and fails
    closed on missing metadata/unresolved placeholders;
  * module files contain no hard-coded default sample id.

Usage: OXO=/path/to/oxo-flow python3 -I test/test_sample_parameterization.py
"""

import importlib.util
import json
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
OXO = os.environ.get("OXO") or shutil.which("oxo-flow") or "oxo-flow"

DEFAULTS = {
    "sample_id": "SRR702070",
    "group_name": "SRR702070_group",
    "sample_alias": "tumor",
    "sample_platform": "ILLUMINA",
    "sample_purity": 1.0,
    "umi_read": "",
    "datatype": "dna",
    "calling": "variants",
}


def run(cmd, cwd=None, env=None, check=False):
    proc = subprocess.run(
        cmd, cwd=str(cwd or ROOT), env=env, capture_output=True, text=True
    )
    if check and proc.returncode != 0:
        raise AssertionError(
            f"command failed rc={proc.returncode}: {' '.join(map(str, cmd))}\n"
            f"{proc.stdout}\n{proc.stderr}"
        )
    return proc


def engine_env(home):
    home.mkdir(parents=True, exist_ok=True)
    tmp = home / "tmp"
    tmp.mkdir(parents=True, exist_ok=True)
    return dict(os.environ, HOME=str(home), TMPDIR=str(tmp))


def render_default_paths():
    """Return the default dry-run output."""
    with tempfile.TemporaryDirectory(prefix="sample-param-default-") as tmp:
        env = engine_env(pathlib.Path(tmp))
        proc = run(
            [OXO, "dry-run", "main.oxoflow", "--samples", "first:1"],
            env=env,
        )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    return proc.stdout + proc.stderr


def check_default_output(out):
    assert "SRR702070" in out, "default dry-run lost the default sample id"
    assert "{config." not in out, "default dry-run has an unexpanded config key"
    for needle in (
        "results/scenarios/SRR702070_group.yaml",
        "--group \"SRR702070_group\"",
        "--alias \"tumor\"",
        "--purity \"1.0\"",
        "ID:SRR702070\\tSM:SRR702070\\tPL:ILLUMINA",
        "--obs tumor=results/observations/freebayes/SRR702070_group/SRR702070.0.bcf",
        "--filename SRR702070_group",
        "--sample-id \"SRR702070\"",
        "--group-name \"SRR702070_group\"",
        "--sample-alias \"tumor\"",
        "--sample-platform \"ILLUMINA\"",
    ):
        assert needle in out, f"default dry-run missing {needle!r}"
    print("  default config: default sample/group paths preserved")


def check_override_output():
    with tempfile.TemporaryDirectory(prefix="sample-param-override-") as tmp_name:
        tmp = pathlib.Path(tmp_name)
        reads = tmp / "reads"
        reads.mkdir()
        for mate in ("1", "2"):
            src = ROOT / "test" / "fixtures" / "raw" / f"SRR702070_{mate}.fastq.gz"
            os.symlink(src, reads / f"NA12878_{mate}.fastq.gz")
        bed = tmp / "targets.bed"
        bed.write_text("1\t100\t200\n")
        env = engine_env(tmp / "home")
        overrides = [
            "--samples", "first:1",
            "sample_id=NA12878",
            "group_name=NA12878_group",
            "reads_dir=" + str(reads),
            "sample_alias=sampleA",
            "sample_platform=DNBSEQ",
            "sample_purity=0.8",
            "umi_read=BX",
            "calling=fusions",
            "fusion_activate=true",
            "maf_activate=true",
            "population_db_activate=true",
            "consensus_activate=true",
            "plugins_activate=true",
            "benchmarking_activate=true",
            "trimming_activate=true",
            "primers_activate=true",
            f"primers_fa1={ROOT / 'test' / 'fixtures' / 'primers_fa1.fa'}",
            f"primers_fa2={ROOT / 'test' / 'fixtures' / 'primers_fa2.fa'}",
            "mutational_burden_activate=true",
            "mutational_signatures_activate=true",
            "sample_swaps_activate=true",
            "testcase_activate=true",
            "testcase_locus=chr1:1000-2000",
            "calling_atomize=true",
            "target_regions=" + str(bed),
        ]
        proc = run([OXO, "dry-run", "main.oxoflow", *overrides], env=env)
    out = proc.stdout + proc.stderr
    assert proc.returncode == 0, out
    assert "{config." not in out, "override dry-run has an unexpanded config key"
    assert "SRR702070" not in out, "override dry-run still contains the default sample id"
    for needle in (
        "results/scenarios/NA12878_group.yaml",
        "--group \"NA12878_group\"",
        "--alias \"sampleA\"",
        "--purity \"0.8\"",
        "results/mapped/vg/NA12878.raw.bam",
        "ID:NA12878\\tSM:NA12878\\tPL:DNBSEQ",
        "results/mapped/star/NA12878.bam",
        "results/arriba/NA12878.fusions.annotated.tsv",
        "--obs sampleA=results/observations/arriba/NA12878_group/NA12878.0.bcf",
        "results/observations/freebayes/NA12878_group/NA12878.0.bcf",
        "results/observations/delly/NA12878_group/NA12878.0.bcf",
        "results/tables/NA12878_group/NA12878_group.some_id.variants.postprocessed.fdr-controlled.parquet",
        "results/tables/NA12878_group/NA12878_group.some_id.fusions.joined.fdr-controlled.parquet",
        "sampleA: allele frequency",
        "FORMAT['AF']['sampleA']",
        "--vcf-tumor-id sampleA",
        "--tumor-id NA12878_group_sampleA",
        "--filename NA12878_group",
        "results/coverage/NA12878_group.csv",
        "results/qc/multiqc/NA12878_group.html",
        "results/trimmed/NA12878.trimmed.bam",
        "results/consensus/NA12878.consensus.pe.mapped.bam",
        "results/mutational_signatures/NA12878_group.some_id.sampleA.context.tsv",
        "results/plots/mutational-burden/NA12878_group.sampleA.curve.mutational-burden.svg",
        "results/somalier/data/NA12878.somalier",
        "--groups '[\"NA12878_group\"]'",
        "results/testcases/NA12878_group/delly/chr1:1000-2000/.completed",
        "results/datavzrd-report/all.some_id.variants.fdr-controlled/index.html",
        "results/datavzrd-report/NA12878_group.coverage/index.html",
        "--output results/datavzrd-report/all.some_id.fusions.fdr-controlled",
        '["NA12878", "sampleA", "NA12878_group", "DNBSEQ", 0.8, "", "BX", "", "dna", "fusions"]',
        "--sample-id \"NA12878\" --group-name \"NA12878_group\" --sample-alias \"sampleA\" "
        "--sample-platform \"DNBSEQ\" --sample-purity \"0.8\" --umi-read \"BX\" "
        "--datatype \"dna\" --calling \"fusions\"",
    ):
        assert needle in out, f"override dry-run missing {needle!r}"

    with tempfile.TemporaryDirectory(prefix="sample-param-bwa-") as tmp_name:
        tmp = pathlib.Path(tmp_name)
        reads = tmp / "reads"
        reads.mkdir()
        for mate in ("1", "2"):
            src = ROOT / "test" / "fixtures" / "raw" / f"SRR702070_{mate}.fastq.gz"
            os.symlink(src, reads / f"NA12878_{mate}.fastq.gz")
        env = engine_env(tmp / "home")
        proc = run(
            [
                OXO, "dry-run", "main.oxoflow", "--samples", "first:1",
                "sample_id=NA12878", "group_name=NA12878_group",
                "reads_dir=" + str(reads), "sample_alias=sampleA",
                "sample_platform=DNBSEQ", "bwa_align_activate=true",
            ],
            env=env,
        )
    out = proc.stdout + proc.stderr
    assert proc.returncode == 0, out
    assert "SRR702070" not in out, "bwa override dry-run still contains the default sample id"
    assert "results/mapped/bwa/NA12878.bam" in out, "bwa override dry-run missing bwa output"
    print("  override config: all rule paths/commands/report metadata moved to the new sample")


def load_script(name, filename):
    spec = importlib.util.spec_from_file_location(name, str(ROOT / "scripts" / filename))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def check_render_scenario():
    rs = load_script("render_scenario", "render_scenario.py")
    default_text = rs.render(
        DEFAULTS["group_name"], DEFAULTS["sample_alias"], DEFAULTS["sample_purity"]
    )
    reference = (ROOT / "resources" / "scenarios" / "SRR702070_group.yaml").read_text()
    assert default_text == reference, "default scenario output changed from the reference file"

    override = rs.render("NA12878_group", "sampleA", 0.8)
    for needle in (
        "  sampleA:\n",
        "      fraction: 0.2\n",
        'somatic_tumor_low: "sampleA:]0.0,0.1[ & normal:0.0"',
        "sample purity 0.8 -> contamination fraction 0.2",
    ):
        assert needle in override, f"override scenario missing {needle!r}"
    try:
        rs.render("G", "tumor", 1.5)
    except SystemExit:
        pass
    else:
        raise AssertionError("invalid purity was not rejected")

    with tempfile.TemporaryDirectory(prefix="render-scenario-") as tmp_name:
        tmp = pathlib.Path(tmp_name)
        custom = tmp / "custom.yaml"
        custom.write_text("samples: {sampleA: {}}\n")
        out = tmp / "out.yaml"
        rs.main(
            [
                "--group", "G", "--alias", "sampleA", "--purity", "0.5",
                "--scenario-file", str(custom), "--output", str(out),
            ]
        )
        assert out.read_text() == custom.read_text(), "custom scenario_file was not copied verbatim"
        bad = tmp / "missing.yaml"
        try:
            rs.main(
                [
                    "--group", "G", "--alias", "tumor", "--purity", "1.0",
                    "--scenario-file", str(bad), "--output", str(out),
                ]
            )
        except SystemExit:
            pass
        else:
            raise AssertionError("missing scenario_file was not rejected")
    print("  render_scenario: default byte-identical, alias/purity override, custom copy, validation")


def check_render_scenario_rule_shell():
    try:
        import tomllib
    except ModuleNotFoundError:  # pragma: no cover - Python < 3.11
        print("  render_scenario rule shell: skipped (tomllib unavailable)")
        return
    data = tomllib.loads((ROOT / "modules" / "calling.oxoflow").read_text())
    rule = next(r for r in data["rules"] if r["name"] == "render_scenario")
    shell = rule["shell"]
    with tempfile.TemporaryDirectory(prefix="render-rule-") as tmp_name:
        tmp = pathlib.Path(tmp_name)
        os.symlink(ROOT / "scripts", tmp / "scripts")
        out = tmp / "results" / "scenarios" / "NA12878_group.yaml"
        log = tmp / "render.log"
        script = tmp / "run.sh"
        script.write_text(
            "set -euo pipefail\n"
            + shell.replace("{config.group_name}", "NA12878_group")
            .replace("{config.sample_alias}", "sampleA")
            .replace("{config.sample_purity}", "0.8")
            .replace("{config.scenario_file}", "")
            .replace("{output}", str(out))
            .replace("{log}", str(log))
        )
        proc = run(["bash", str(script)], cwd=tmp)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        text = out.read_text()
        assert "  sampleA:\n" in text and "fraction: 0.2" in text
        assert "--group" not in text and "{config." not in text
    print("  render_scenario rule shell: executed with override metadata")


def check_report_variables():
    rv = load_script("report_variables", "report_variables.py")
    for rel in (
        "variant-calls.variables.json",
        "gene-coverage.variables.json",
        "fusion-calls.variables.json",
    ):
        doc = json.loads((ROOT / "resources" / "datavzrd" / rel).read_text())
        rendered = rv.render_variables_document(doc, DEFAULTS)
        text = json.dumps(rendered)
        assert "__" not in text, f"{rel}: unresolved token in default render"
        default_sample = {
            "variant-calls.variables.json": "results/tables/SRR702070_group/SRR702070_group.some_id.variants.postprocessed.fdr-controlled.parquet",
            "fusion-calls.variables.json": "results/tables/SRR702070_group/SRR702070_group.some_id.fusions.joined.fdr-controlled.parquet",
            "gene-coverage.variables.json": "results/coverage/SRR702070_group.csv",
        }[rel]
        assert default_sample in text, f"{rel}: default path missing"
        override_meta = dict(
            DEFAULTS,
            sample_id="NA12878",
            group_name="NA12878_group",
            sample_alias="sampleA",
            sample_platform="DNBSEQ",
            sample_purity=0.8,
            umi_read="BX",
            calling="fusions",
        )
        overridden = json.dumps(rv.render_variables_document(doc, override_meta))
        assert "SRR702070" not in overridden, f"{rel}: default id remains after override"
        assert "NA12878_group" in overridden
        if rel != "gene-coverage.variables.json":
            assert "sampleA" in overridden
            row = json.loads(overridden)["params"]["samples"]["data"][0]
            assert row[:5] == ["NA12878", "sampleA", "NA12878_group", "DNBSEQ", 0.8], row
            assert row[6:] == ["BX", "", "dna", "fusions"], row
    doc = json.loads((ROOT / "resources" / "datavzrd" / "variant-calls.variables.json").read_text())
    incomplete = dict(DEFAULTS)
    incomplete.pop("group_name")
    try:
        rv.render_variables_document(doc, incomplete)
    except ValueError as exc:
        assert "group_name" in str(exc)
    else:
        raise AssertionError("missing metadata key was not rejected")
    print("  report_variables: default/override substitution and fail-closed metadata check")


def check_no_hardcoded_sample_in_modules():
    offenders = []
    for path in sorted((ROOT / "modules").glob("*.oxoflow")):
        for lineno, line in enumerate(path.read_text().splitlines(), 1):
            if "SRR702070" in line:
                offenders.append(f"{path.name}:{lineno}: {line.strip()}")
    assert not offenders, "hard-coded default sample id in modules:\n" + "\n".join(offenders)
    main_text = (ROOT / "main.oxoflow").read_text()
    non_comment = [
        line for line in main_text.splitlines()
        if "SRR702070" in line and not line.lstrip().startswith("#")
    ]
    assert len(non_comment) == 4, non_comment
    print("  static: modules contain no hard-coded default sample id")


def main():
    check_no_hardcoded_sample_in_modules()
    check_default_output(render_default_paths())
    check_override_output()
    check_render_scenario()
    check_render_scenario_rule_shell()
    check_report_variables()
    print("PASS: sample/group parameterization checks")
    return 0


if __name__ == "__main__":
    sys.exit(main())
