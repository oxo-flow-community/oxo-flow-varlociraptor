#!/usr/bin/env python3
"""Sample/group parameterization tests (executed, offline).

Verifies that the configured sample metadata drives every rule path, shell,
scenario and report entry:
  * default config renders the shipped default sample/group paths;
  * a full override (new sample_id/group_name/alias/platform/purity plus all
    gated branches) moves every command away from the default literals;
  * render_scenario.py renders the default scenario byte-identically, quotes
    YAML-ambiguous alias keys, honours sample_alias/sample_purity, validates
    and copies custom scenario YAML through the conservative Varlociraptor
    preflight (raw YAML scalar forms matching serde_yaml 0.8.26 including
    radix-plus and 128-bit f64 rejection, l2fc literal grammar,
    formulas/universes, inheritance/ploidy, duplicate keys, explicit null
    options; shared anchors/aliases and multi-line flow accepted; BOM, merge
    keys, unknown fields, malformed YAML, cyclic aliases and non-string keys
    rejected; nested-parenthesis formulas parsed linearly with a conservative
    10-level depth cap), and rejects invalid purity/identifiers, wrong sample
    keys or missing default events;
  * report_variables.py substitutes the datavzrd metadata tokens (without
    rescanning substituted values containing paired __), reproduces the prior
    baseline variables documents (including the fusions report under its
    gating calling value), and fails closed on missing/invalid metadata,
    template __...__ placeholders and out-of-range purity;
  * population_db_alias follows sample_alias by default so a custom alias
    selects the same sample from the final-calls VCF;
  * metadata::validate_metadata envvars cover all metadata keys and every
    other rule depends on it; metadata values in commands are quoted;
  * module files contain no hard-coded default sample id.

Usage: OXO=/path/to/oxo-flow python3 -I test/test_sample_parameterization.py
"""

import importlib.util
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile
import time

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
        "--obs \"tumor=results/observations/freebayes/SRR702070_group/SRR702070.0.bcf\"",
        "--filename \"SRR702070_group\"",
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
            "umi_read=fq1",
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
        "--obs \"sampleA=results/observations/arriba/NA12878_group/NA12878.0.bcf\"",
        "results/observations/freebayes/NA12878_group/NA12878.0.bcf",
        "results/observations/delly/NA12878_group/NA12878.0.bcf",
        "results/tables/NA12878_group/NA12878_group.some_id.variants.postprocessed.fdr-controlled.parquet",
        "results/tables/NA12878_group/NA12878_group.some_id.fusions.joined.fdr-controlled.parquet",
        "sampleA: allele frequency",
        "FORMAT['AF']['sampleA']",
        "--vcf-tumor-id \"sampleA\"",
        "--tumor-id \"NA12878_group_sampleA\"",
        "--filename \"NA12878_group\"",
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
        "--samples-from-env",
        "--sample-id \"NA12878\" --group-name \"NA12878_group\" --sample-alias \"sampleA\" "
        "--sample-platform \"DNBSEQ\" --sample-purity \"0.8\" --umi-read \"fq1\" "
        "--datatype \"dna\" --calling \"fusions\"",
        # population_db_alias defaults to empty and follows sample_alias:
        # the population filter selects the same sample as the final calls.
        'pop_db_alias=""',
        '[ -n "$pop_db_alias" ] || pop_db_alias="sampleA"',
        'bcftools view --samples "$pop_db_alias"',
        'bcftools reheader -s <(echo "NA12878_group")',
    ):
        assert needle in out, f"override dry-run missing {needle!r}"
    assert "--samples tumor" not in out, "override dry-run still selects the default population alias"
    assert "results/metadata-validation.json" in out, "validator rule missing from override plan"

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


CUSTOM_SCENARIO = """# custom scenario
samples:
  sampleA:
    resolution: 0.01
    universe: "[0.0,1.0]"
    contamination:
      by: normal
      fraction: 0.5
  normal:
    resolution: 0.1
events:
  somatic_tumor_low: "sampleA:]0.0,0.1[ & normal:0.0"
  somatic_tumor_medium: "sampleA:[0.1,0.3[ & normal:0.0"
  somatic_tumor_high: "sampleA:[0.3,1.0] & normal:0.0"
  somatic_normal: "normal:]0.0,0.5["
  germline_hom: "normal:1.0"
  germline_het: "normal:0.5"
"""


def check_render_scenario():
    import yaml

    rs = load_script("render_scenario", "render_scenario.py")
    default_text = rs.render(
        DEFAULTS["group_name"], DEFAULTS["sample_alias"], DEFAULTS["sample_purity"]
    )
    reference = (ROOT / "resources" / "scenarios" / "SRR702070_group.yaml").read_text()
    assert default_text == reference, "default scenario output changed from the reference file"
    rs.validate_scenario_text(default_text, DEFAULTS["sample_alias"])

    override = rs.render("NA12878_group", "sampleA", 0.8)
    for needle in (
        "  sampleA:\n",
        "      fraction: 0.2\n",
        'somatic_tumor_low: "sampleA:]0.0,0.1[ & normal:0.0"',
        "sample purity 0.8 -> contamination fraction 0.2",
    ):
        assert needle in override, f"override scenario missing {needle!r}"
    rs.validate_scenario_text(override, "sampleA")

    # N3: numeric/boolean/null/keyword aliases must be emitted as quoted YAML
    # string keys so serde_yaml's BTreeMap<String, Sample> sees the configured
    # alias, and must round-trip through PyYAML as strings.
    for ambiguous in ("123", "0x10", "true", "false", "null", "on", "yes"):
        text = rs.render("G", ambiguous, 0.5)
        rs.validate_scenario_text(text, ambiguous)
        parsed = yaml.safe_load(text)
        assert set(parsed["samples"]) == {ambiguous, "normal"}, (ambiguous, parsed["samples"])
        assert all(isinstance(key, str) for key in parsed["samples"]), parsed["samples"]

    for bad_purity in (1.5, 2.0, -0.1, "nan", "inf"):
        try:
            rs.render("G", "tumor", bad_purity)
        except SystemExit:
            pass
        else:
            raise AssertionError(f"invalid purity {bad_purity!r} was not rejected")
    for bad_alias in ("a'b", 'a"b', "a b", "", "a:b", "normal", "-x", "--", "-g"):
        try:
            rs.render("G", bad_alias, 0.5)
        except SystemExit:
            pass
        else:
            raise AssertionError(f"invalid alias {bad_alias!r} was not rejected")

    events = (
        "events:\n"
        '  somatic_tumor_low: "sampleA:]0.0,0.1[ & normal:0.0"\n'
        '  somatic_tumor_medium: "sampleA:[0.1,0.3[ & normal:0.0"\n'
        '  somatic_tumor_high: "sampleA:[0.3,1.0] & normal:0.0"\n'
        '  somatic_normal: "normal:]0.0,0.5["\n'
        '  germline_hom: "normal:1.0"\n'
        '  germline_het: "normal:0.5"\n'
    )
    valid_yaml_styles = {
        "block": CUSTOM_SCENARIO,
        "flow": (
            "---\n"
            "samples: {sampleA: {}, normal: {}}\n"
            "events: {somatic_tumor_low: 'sampleA:]0.0,0.1[ & normal:0.0', "
            "somatic_tumor_medium: 'sampleA:[0.1,0.3[ & normal:0.0', "
            "somatic_tumor_high: 'sampleA:[0.3,1.0] & normal:0.0', "
            "somatic_normal: 'normal:]0.0,0.5[', germline_hom: 'normal:1.0', "
            "germline_het: 'normal:0.5'}\n"
        ),
        "inline_anchor": (
            "samples: &samples\n"
            "  sampleA: {}\n"
            "  normal: {}\n" + events
        ),
        "alias_in_samples": (
            "samples:\n"
            "  sampleA: &base_sample\n"
            "    resolution: 0.01\n"
            "    universe: \"[0.0,1.0]\"\n"
            "  normal: *base_sample\n" + events
        ),
        "multiline_flow": (
            "samples: {\n"
            "  sampleA: {},\n"
            "  normal: {}\n"
            "}\n"
            "events: {\n"
            "  somatic_tumor_low: 'sampleA:]0.0,0.1[ & normal:0.0',\n"
            "  somatic_tumor_medium: 'sampleA:[0.1,0.3[ & normal:0.0',\n"
            "  somatic_tumor_high: 'sampleA:[0.3,1.0] & normal:0.0',\n"
            "  somatic_normal: 'normal:]0.0,0.5[',\n"
            "  germline_hom: 'normal:1.0',\n"
            "  germline_het: 'normal:0.5'\n"
            "}\n"
        ),
        "explicit_nulls": (
            "samples:\n"
            "  sampleA:\n"
            "    contamination: null\n"
            "    universe: null\n"
            "    ploidy: null\n"
            "    inheritance: null\n"
            "    sex: null\n"
            "    somatic-effective-mutation-rate: null\n"
            "    germline-mutation-rate: null\n"
            "  normal: {}\n"
            + events
            + "species: null\n"
        ),
        "species_null_fields": (
            "samples:\n  sampleA: {}\n  normal: {}\n" + events
            + "species:\n  heterozygosity: null\n"
            "  germline-mutation-rate: null\n"
            "  somatic-effective-mutation-rate: null\n"
            "  ploidy: null\n  genome-size: null\n"
        ),
        "rich_schema": (
            "samples:\n"
            "  sampleA:\n"
            "    resolution: 0.01\n"
            "    universe: {all: \"0.0 | 1.0\", chr1: \"[0.0,1.0]\"}\n"
            "    contamination: {by: normal, fraction: 0.2}\n"
            "    inheritance: {clonal: {from: normal, somatic: true}}\n"
            "    ploidy: {all: 2, chrX: 1}\n"
            "    sex: female\n"
            "  normal:\n"
            "    inheritance: {mendelian: {from: [sampleA, normal]}}\n"
            + events
            + "expressions:\n"
            "  reusable: \"sampleA:0.5\"\n"
            "species:\n"
            "  heterozygosity: 0.001\n"
            "  variant-fractions: {indel: 0.01, mnv: 0.001, sv: 0.01}\n"
            "  ploidy: {male: {all: 2}, female: 2}\n"
        ),
        "raw_scalars_valid": (
            "samples:\n"
            "  sampleA:\n"
            "    resolution: +0.5\n"
            "    universe: \"0.5\"\n"
            "    contamination: {by: normal, fraction: .5}\n"
            "    inheritance: {clonal: {from: normal, somatic: false}}\n"
            "    ploidy: 0o10\n"
            "    sex: female\n"
            "    germline-mutation-rate: .inf\n"
            "    somatic-effective-mutation-rate: 0x10\n"
            "    fragment_end_bias: true\n"
            "  normal:\n"
            "    resolution: \"0.5\"\n"
            "    ploidy: 0x2\n"
            "    sex: \"male\"\n"
            "    fragment_end_bias: false\n"
            "events:\n"
            "  somatic_tumor_low: true\n"
            "  somatic_tumor_medium: false\n"
            "  somatic_tumor_high: \"true\"\n"
            "  somatic_normal: \"l2fc(sampleA,normal) > 0.5\"\n"
            "  germline_hom: \"l2fc( sampleA,normal ) > 0.5\"\n"
            "  germline_het: \"normal:0.5\"\n"
            "species:\n"
            "  heterozygosity: .nan\n"
            "  ploidy: {male: 0b10, female: 2}\n"
        ),
        "shared_ploidy_alias": (
            "samples:\n  sampleA: {}\n  normal: {}\n" + events
            + "species:\n"
            "  ploidy:\n"
            "    male: &p {all: 2}\n"
            "    female: *p\n"
        ),
        "empty_optional_fields": (
            "samples:\n"
            "  sampleA:\n"
            "    contamination:\n"
            "    universe:\n"
            "    ploidy:\n"
            "    inheritance:\n"
            "    sex:\n"
            "    somatic-effective-mutation-rate:\n"
            "    germline-mutation-rate:\n"
            "  normal: {}\n"
            + events
            + "species:\n"
            "  heterozygosity:\n"
            "  germline-mutation-rate:\n"
            "  somatic-effective-mutation-rate:\n"
            "  ploidy:\n"
            "  genome-size:\n"
        ),
        "empty_species_null": (
            "samples:\n  sampleA: {}\n  normal: {}\n" + events
            + "species:\n"
        ),
        "f64_int_boundaries_valid": (
            "samples:\n"
            "  sampleA:\n"
            "    resolution: 0.01\n"
            "    germline-mutation-rate: 18446744073709551615\n"
            "    somatic-effective-mutation-rate: -9223372036854775808\n"
            "  normal:\n"
            "    resolution: 0.1\n"
            + events
            + "species:\n"
            "  heterozygosity: 340282366920938463463374607431768211456\n"
            "  germline-mutation-rate: -170141183460469231731687303715884105729\n"
            "  somatic-effective-mutation-rate: 9223372036854775807\n"
            "  genome-size: -9223372036854775808\n"
            "  variant-fractions: {indel: 18446744073709551615, "
            "mnv: 9223372036854775808, "
            "sv: 340282366920938463463374607431768211456}\n"
        ),
        "radix_plus_valid": (
            "samples:\n"
            "  sampleA:\n"
            "    resolution: 0.01\n"
            "    ploidy: 0x+10\n"
            "    contamination: {by: normal, fraction: 0b+1}\n"
            "    germline-mutation-rate: 0x+10\n"
            "    somatic-effective-mutation-rate: +0o+10\n"
            "  normal:\n"
            "    resolution: 0.1\n"
            "    ploidy: {all: 0o+10}\n"
            + events
            + "species:\n"
            "  heterozygosity: 0o+10\n"
            "  ploidy: 0x+10\n"
            "  variant-fractions: {indel: 0x+10, mnv: 0o+10, sv: 0b+10}\n"
        ),
        "radix_plus_sex_ploidy_valid": (
            "samples:\n  sampleA: {}\n  normal: {}\n" + events
            + "species:\n"
            "  ploidy: {male: {all: 0x+10}, female: +0o+10}\n"
        ),
    }
    # R3-2: match Varlociraptor's serde_yaml 0.8 / deny_unknown_fields
    # contract — BOM, merge keys and unknown fields are rejected, not accepted.
    malformed_yaml = {
        "unclosed_samples": (
            "samples: {sampleA: {}, normal: {}\n" + events,
            "could not be parsed",
        ),
        "unclosed_events": (
            "samples: {sampleA: {}, normal: {}}\n"
            "events: {somatic_tumor_low: a, somatic_tumor_medium: b, "
            "somatic_tumor_high: c, somatic_normal: d, germline_hom: e, "
            "germline_het: f\n",
            "could not be parsed",
        ),
        "trailing_garbage": (
            "samples: {sampleA: {}, normal: {}} GARBAGE\n" + events,
            "could not be parsed",
        ),
        "unbalanced_quote": (
            "samples:\n  'sampleA: {}\n  normal: {}\n" + events,
            "could not be parsed",
        ),
        "bom": (
            "﻿" + CUSTOM_SCENARIO,
            "UTF-8 BOM",
        ),
        "top_level_anchor_base": (
            "base: &b\n  sampleA: {}\n  normal: {}\n"
            "samples: *b\n" + events,
            "unknown top-level",
        ),
        "merge_top_level_base": (
            "base: &b\n  sampleA: {}\n  normal: {}\n"
            "samples:\n  <<: *b\n" + events,
            "merge key",
        ),
        "merge_inline": (
            "samples:\n  sampleA: {resolution: 0.01}\n"
            "  normal:\n    <<: {resolution: 0.1}\n" + events,
            "merge key",
        ),
        "unknown_top_level": (
            "foo: 1\nsamples:\n  sampleA: {}\n  normal: {}\n" + events,
            "unknown top-level",
        ),
        "unknown_sample_field": (
            "samples:\n  sampleA: {bogus: 1}\n  normal: {}\n" + events,
            "unknown field",
        ),
        "bad_contamination": (
            "samples:\n  sampleA: {contamination: {by: normal}}\n"
            "  normal: {}\n" + events,
            "contamination requires",
        ),
        "bad_resolution": (
            "samples:\n  sampleA: {resolution: 2.0}\n  normal: {}\n" + events,
            "resolution",
        ),
        "bad_species_field": (
            "samples:\n  sampleA: {}\n  normal: {}\n" + events
            + "species:\n  bogus: 1\n",
            "unknown field",
        ),
        "bad_formula_type": (
            "samples:\n  sampleA: {}\n  normal: {}\n"
            "events:\n"
            "  somatic_tumor_low: [a]\n  somatic_tumor_medium: b\n"
            "  somatic_tumor_high: c\n  somatic_normal: d\n"
            "  germline_hom: e\n  germline_het: f\n",
            "formula string",
        ),
        "invalid_formula_bogus": (
            CUSTOM_SCENARIO.replace(
                'somatic_tumor_low: "sampleA:]0.0,0.1[ & normal:0.0"',
                'somatic_tumor_low: "bogus"', 1,
            ),
            "not a valid Varlociraptor formula",
        ),
        "invalid_formula_range": (
            CUSTOM_SCENARIO.replace(
                'somatic_tumor_low: "sampleA:]0.0,0.1[ & normal:0.0"',
                'somatic_tumor_low: "sampleA:not a valid range"', 1,
            ),
            "not a valid Varlociraptor formula",
        ),
        "invalid_expression_formula": (
            CUSTOM_SCENARIO + "expressions:\n  bad: \"bogus\"\n",
            "not a valid Varlociraptor formula",
        ),
        "invalid_universe_string": (
            "samples:\n  sampleA: {universe: \"not a universe\"}\n"
            "  normal: {}\n" + events,
            "not a valid Varlociraptor VAF universe",
        ),
        "invalid_universe_empty": (
            "samples:\n  sampleA: {universe: \"\"}\n"
            "  normal: {}\n" + events,
            "not a valid Varlociraptor VAF universe",
        ),
        "invalid_universe_map": (
            "samples:\n  sampleA: {universe: {all: 123}}\n"
            "  normal: {}\n" + events,
            "VAF universe string",
        ),
        "invalid_inheritance_string": (
            "samples:\n  sampleA: {inheritance: mendelean}\n"
            "  normal: {}\n" + events,
            "inheritance",
        ),
        "invalid_inheritance_clonal": (
            "samples:\n  sampleA: {inheritance: {clonal: {from: normal}}}\n"
            "  normal: {}\n" + events,
            "missing field",
        ),
        "invalid_ploidy_negative": (
            "samples:\n  sampleA: {ploidy: -2}\n  normal: {}\n" + events,
            "ploidy",
        ),
        "invalid_ploidy_large": (
            "samples:\n  sampleA: {ploidy: 4294967296}\n  normal: {}\n" + events,
            "4294967295",
        ),
        "invalid_ploidy_map": (
            "samples:\n  sampleA: {ploidy: {all: two}}\n  normal: {}\n" + events,
            "unsigned 32-bit integer",
        ),
        "invalid_species_ploidy_string": (
            "samples:\n  sampleA: {}\n  normal: {}\n" + events
            + "species:\n  ploidy: \"2\"\n",
            "unsigned 32-bit integer",
        ),
        "invalid_species_ploidy_float": (
            "samples:\n  sampleA: {}\n  normal: {}\n" + events
            + "species:\n  ploidy: 1.5\n",
            "unsigned 32-bit integer",
        ),
        "duplicate_top_level_samples": (
            "samples:\n  sampleA: {}\n  normal: {}\n"
            "samples:\n  sampleA: {}\n  normal: {}\n" + events,
            "duplicate key",
        ),
        "duplicate_sample_field": (
            "samples:\n  sampleA:\n    resolution: 0.01\n"
            "    resolution: 0.1\n  normal: {}\n" + events,
            "duplicate key",
        ),
        "complex_mapping_key": (
            "samples:\n  ? [a, b]\n  : x\n  normal: {}\n" + events,
            "complex mapping key",
        ),
        "cyclic_alias": (
            "a: &a [*a]\nsamples:\n  sampleA: {}\n  normal: {}\n" + events,
            "unknown top-level",
        ),
    }

    # R5-1/R5-2/R5-3/R5-4: inspect the raw serde_yaml-compatible preflight.
    event_line = '  somatic_tumor_low: "sampleA:]0.0,0.1[ & normal:0.0"\n'

    def _event_doc(value):
        return CUSTOM_SCENARIO.replace(
            event_line, f"  somatic_tumor_low: {value}\n", 1
        )

    def _sample_field_doc(field, replace_resolution=False):
        if replace_resolution:
            return CUSTOM_SCENARIO.replace(
                "    resolution: 0.01\n", f"    {field}\n", 1
            )
        return CUSTOM_SCENARIO.replace(
            "    resolution: 0.01\n",
            f"    resolution: 0.01\n    {field}\n", 1,
        )

    def _contamination_doc(by="normal", fraction="0.5"):
        return CUSTOM_SCENARIO.replace(
            "    contamination:\n      by: normal\n      fraction: 0.5\n",
            f"    contamination:\n      by: {by}\n      fraction: {fraction}\n",
            1,
        )

    def _universe_doc(value):
        return CUSTOM_SCENARIO.replace(
            '    universe: "[0.0,1.0]"\n', f"    universe: {value}\n", 1
        )

    malformed_yaml.update({
        "l2fc_space_before_paren": (
            _event_doc('"l2fc (sampleA,normal) > 0.5"'),
            "not a valid Varlociraptor formula",
        ),
        "l2fc_comment_before_paren": (
            _event_doc('"l2fc/*x*/(sampleA,normal) > 0.5"'),
            "not a valid Varlociraptor formula",
        ),
        "l2fc_space_comment_before_paren": (
            _event_doc('"l2fc /*x*/ (sampleA,normal) > 0.5"'),
            "not a valid Varlociraptor formula",
        ),
        "expression_true_cap": (
            CUSTOM_SCENARIO + "expressions:\n  e: True\n",
            "not a valid Varlociraptor formula",
        ),
        "universe_plain_number": (
            _universe_doc("0.5"),
            "VAF universe string",
        ),
        "universe_map_plain_number": (
            _universe_doc("{all: 0.5}"),
            "VAF universe string",
        ),
        "sex_bool": (
            _sample_field_doc("sex: true"),
            "sex must be a string",
        ),
        "sex_number": (
            _sample_field_doc("sex: 123"),
            "sex must be a string",
        ),
        "ploidy_map_key_number": (
            _sample_field_doc("ploidy: {1: 2}"),
            "ploidy",
        ),
        "species_ploidy_cycle": (
            CUSTOM_SCENARIO + "species:\n  ploidy: &p\n    male: *p\n",
            "cyclic mapping",
        ),
        "species_ploidy_shared_bad_value": (
            CUSTOM_SCENARIO + "species:\n  ploidy:\n"
            "    male: &p {all: 02}\n    female: *p\n",
            "unsigned 32-bit integer",
        ),
        "explicit_scalar_tag": (
            _sample_field_doc("fragment_end_bias: !!bool true"),
            "explicit YAML scalar tags",
        ),
    })
    for scalar in ("True", "TRUE", "yes", "on", "False", "FALSE", "no", "off"):
        malformed_yaml[f"event_scalar_{scalar}"] = (
            _event_doc(scalar),
            "not a valid Varlociraptor formula",
        )
    for scalar in ("True", "yes", "on", "off", '"true"', "null"):
        malformed_yaml[f"fragment_end_bias_{scalar}".replace('"', "quoted")] = (
            _sample_field_doc(f"fragment_end_bias: {scalar}"),
            "boolean",
        )
    for scalar in ("yes", "True", "TRUE", '"true"', "null"):
        malformed_yaml[f"clonal_somatic_{scalar}".replace('"', "quoted")] = (
            _sample_field_doc(
                f"inheritance: {{clonal: {{from: normal, somatic: {scalar}}}}}"
            ),
            "boolean",
        )
    for scalar in ("02", "1_0", '"2"', "true", "2.0", "-2", "4294967296",
                   "{all: two}"):
        name = scalar.replace('"', "quoted").replace(":", "_").replace(" ", "")
        malformed_yaml[f"ploidy_{name}"] = (
            _sample_field_doc(f"ploidy: {scalar}"),
            "ploidy",
        )
    for scalar in ('" 0.01 "', '"0_01e-1"', "true", "null", ".nan"):
        name = scalar.replace('"', "quoted").strip('"').replace(" ", "_")
        malformed_yaml[f"resolution_{name}"] = (
            _sample_field_doc(f"resolution: {scalar}", replace_resolution=True),
            "resolution",
        )
    for key in ("germline-mutation-rate", "somatic-effective-mutation-rate"):
        for scalar in ("1_0", '"0.01"', "true"):
            name = scalar.replace('"', "quoted")
            malformed_yaml[f"{key}_{name}"] = (
                _sample_field_doc(f"{key}: {scalar}"),
                key,
            )
    for fraction in ("1_0", '"0.2"', ".nan", "1.2", "-0.1"):
        name = fraction.replace('"', "quoted")
        malformed_yaml[f"contamination_fraction_{name}"] = (
            _contamination_doc(fraction=fraction),
            "fraction",
        )
    malformed_yaml["contamination_by_null"] = (
        _contamination_doc(by="null"),
        "contamination.by",
    )

    # R6-1: serde_yaml 0.8.26 resolves u128/i128-only decimal integers, but
    # serde's f64 visitor rejects visit_u128/visit_i128; all 9 unbounded f64
    # fields must reject them (while u64/i64 and beyond-i128 f64 fallbacks pass).
    u128_value = "18446744073709551616"
    for key in ("germline-mutation-rate", "somatic-effective-mutation-rate"):
        malformed_yaml[f"u128_sample_{key}"] = (
            _sample_field_doc(f"{key}: {u128_value}"),
            "128-bit integer",
        )
    for key in (
        "heterozygosity", "germline-mutation-rate",
        "somatic-effective-mutation-rate", "genome-size",
    ):
        malformed_yaml[f"u128_species_{key}"] = (
            CUSTOM_SCENARIO + f"species:\n  {key}: {u128_value}\n",
            "128-bit integer",
        )
    for key in ("indel", "mnv", "sv"):
        malformed_yaml[f"u128_vfrac_{key}"] = (
            CUSTOM_SCENARIO
            + f"species:\n  variant-fractions: {{{key}: {u128_value}}}\n",
            "128-bit integer",
        )
    for index, value in enumerate((
        "18446744073709551616",
        "+18446744073709551616",
        "100000000000000000000",
        "340282366920938463463374607431768211455",
        "-9223372036854775809",
        "-170141183460469231731687303715884105728",
        "-100000000000000000000",
        "1" * 4300,
        "1" * 4301,
        "1" * 5000,
    )):
        malformed_yaml[f"f64_integer_reject_{index}"] = (
            _sample_field_doc(f"germline-mutation-rate: {value}"),
            "germline-mutation-rate",
        )

    # R6-2: Rust from_str_radix accepts one leading '+' after the radix
    # prefix (0x+10/0o+10/0b+10 and +0x...), so these are u64 integers, not
    # strings: numeric fields accept them while Sex/untagged map keys reject.
    for index, value in enumerate((
        "0x+10", "0o+10", "0b+10", "+0x+10", "+0o+10", "+0b+10",
    )):
        malformed_yaml[f"sex_radix_plus_{index}"] = (
            _sample_field_doc(f"sex: {value}"),
            "sex must be a string",
        )
    malformed_yaml["ploidy_key_radix_plus"] = (
        _sample_field_doc("ploidy: {0x+10: 2}"),
        "ploidy",
    )
    malformed_yaml["universe_key_radix_plus"] = (
        _universe_doc('{0o+10: "0.5"}'),
        "contig keys",
    )
    malformed_yaml["species_ploidy_key_radix_plus"] = (
        CUSTOM_SCENARIO + "species:\n  ploidy: {0b+10: 2}\n",
        "species.ploidy",
    )
    malformed_yaml["rate_negative_radix_plus"] = (
        _sample_field_doc("germline-mutation-rate: -0x+10"),
        "germline-mutation-rate",
    )

    # R6-3: >4300-digit decimals must fail cleanly (no Python int-limit
    # ValueError traceback) in numeric and ploidy paths.
    malformed_yaml["ploidy_huge_decimal"] = (
        _sample_field_doc("ploidy: " + "1" * 5000),
        "ploidy",
    )

    with tempfile.TemporaryDirectory(prefix="render-scenario-") as tmp_name:
        tmp = pathlib.Path(tmp_name)
        custom = tmp / "custom.yaml"
        custom.write_text(CUSTOM_SCENARIO)
        out = tmp / "out.yaml"
        for name, doc in valid_yaml_styles.items():
            src = tmp / f"valid-{name}.yaml"
            src.write_text(doc)
            dst = tmp / f"valid-{name}.out.yaml"
            rs.main(
                [
                    "--group", "G", "--alias", "sampleA", "--purity", "0.5",
                    "--scenario-file", str(src), "--output", str(dst),
                ]
            )
            assert dst.read_text() == doc, f"{name}: custom scenario was not copied verbatim"

        # N3/R5-2: quoted numeric sample key is valid. Rejecting an unquoted
        # numeric key is a deliberate *port* constraint: serde_yaml actually
        # deserializes BTreeMap<String, Sample> keys with deserialize_str and
        # therefore coerces 123 to "123"; the port requires explicitly string
        # YAML keys to avoid ambiguous hand-authored scenario keys.
        quoted_numeric = (
            'samples:\n  "123": {}\n  normal: {}\n'
            "events:\n"
            '  somatic_tumor_low: "123:]0.0,0.1[ & normal:0.0"\n'
            '  somatic_tumor_medium: "123:[0.1,0.3[ & normal:0.0"\n'
            '  somatic_tumor_high: "123:[0.3,1.0] & normal:0.0"\n'
            '  somatic_normal: "normal:]0.0,0.5["\n'
            '  germline_hom: "normal:1.0"\n'
            '  germline_het: "normal:0.5"\n'
        )
        quoted_src = tmp / "quoted-numeric.yaml"
        quoted_src.write_text(quoted_numeric)
        rs.main(
            [
                "--group", "G", "--alias", "123", "--purity", "0.5",
                "--scenario-file", str(quoted_src),
                "--output", str(tmp / "quoted-numeric.out.yaml"),
            ]
        )
        unquoted_numeric = quoted_numeric.replace('"123": {}', "123: {}")
        unquoted_src = tmp / "unquoted-numeric.yaml"
        unquoted_src.write_text(unquoted_numeric)
        try:
            rs.main(
                [
                    "--group", "G", "--alias", "123", "--purity", "0.5",
                    "--scenario-file", str(unquoted_src),
                    "--output", str(tmp / "unquoted-numeric.out.yaml"),
                ]
            )
        except SystemExit as exc:
            assert "must be strings" in str(exc), str(exc)
        else:
            raise AssertionError("unquoted numeric sample key was accepted")

        # Purity is validated even when a custom scenario is supplied.
        try:
            rs.main(
                [
                    "--group", "G", "--alias", "sampleA", "--purity", "2.0",
                    "--scenario-file", str(custom), "--output", str(tmp / "bad-purity.yaml"),
                ]
            )
        except SystemExit:
            pass
        else:
            raise AssertionError("custom scenario path bypassed purity validation")

        wrong_key = tmp / "wrong-key.yaml"
        wrong_key.write_text(CUSTOM_SCENARIO.replace("  sampleA:\n", "  wrongAlias:\n", 1))
        missing_event = tmp / "missing-event.yaml"
        missing_event.write_text(CUSTOM_SCENARIO.replace(
            '  germline_het: "normal:0.5"\n', "", 1
        ))
        for bad_doc, expected in (
            (wrong_key, "sample keys"),
            (missing_event, "germline_het"),
        ):
            try:
                rs.main(
                    [
                        "--group", "G", "--alias", "sampleA", "--purity", "0.5",
                        "--scenario-file", str(bad_doc), "--output", str(tmp / "bad-out.yaml"),
                    ]
                )
            except SystemExit as exc:
                assert expected in str(exc), (expected, str(exc))
            else:
                raise AssertionError(f"invalid custom scenario was not rejected ({expected})")
        for name, (doc, expected_error) in malformed_yaml.items():
            bad_doc = tmp / f"malformed-{name}.yaml"
            bad_doc.write_text(doc)
            try:
                rs.main(
                    [
                        "--group", "G", "--alias", "sampleA", "--purity", "0.5",
                        "--scenario-file", str(bad_doc),
                        "--output", str(tmp / f"malformed-{name}.out.yaml"),
                    ]
                )
            except SystemExit as exc:
                assert expected_error in str(exc), (name, expected_error, str(exc))
            else:
                raise AssertionError(f"malformed YAML ({name}) was accepted")
        # R5-4/R6-4: parser is linear, and nesting is capped at conservative
        # depth 10 (upstream pest grows ~3^depth: depth 12 ~4.7s, depth 13
        # ~13.8s, depth 14 >15s in the review probe). Depth <=10 is fast;
        # 11+ fails closed quickly instead of passing a formula that stalls
        # canonical Varlociraptor parsing.
        for depth in (1, 5, 10):
            nested = "normal:0.5 & " + "(" * depth + "normal:0.5" + ")" * depth
            doc = _event_doc(json.dumps(nested))
            started = time.monotonic()
            rs.validate_scenario_text(doc, "sampleA")
            elapsed = time.monotonic() - started
            assert elapsed < 1.0, (depth, elapsed)
        for depth in (11, 12, 40, 200):
            nested = "normal:0.5 & " + "(" * depth + "normal:0.5" + ")" * depth
            started = time.monotonic()
            try:
                rs.validate_scenario_text(_event_doc(json.dumps(nested)), "sampleA")
            except Exception as exc:
                assert "maximum depth" in str(exc), (depth, str(exc))
            else:
                raise AssertionError(f"over-deep formula depth {depth} was accepted")
            assert time.monotonic() - started < 1.0, depth
        # Leading parenthesized operand and negation chains share the cap.
        for depth, should_pass in ((10, True), (11, False)):
            leading = "(" * depth + "sampleA:0.5" + ")" * depth + " & normal:0.0"
            negated = "!" * depth + "sampleA:0.5"
            for nested in (leading, negated):
                try:
                    rs.validate_scenario_text(_event_doc(json.dumps(nested)), "sampleA")
                except Exception as exc:
                    assert not should_pass, (depth, nested, str(exc))
                    assert "maximum depth" in str(exc), str(exc)
                else:
                    assert should_pass, (depth, nested)

        # R6-3: >4300-digit sex is a YAML string per serde_yaml fallback and
        # accepted cleanly; huge explicit sample keys reject cleanly (port
        # requires exactly sampleA+normal) with no int-limit traceback.
        huge_digits = "1" * 5000
        huge_sex = CUSTOM_SCENARIO.replace(
            "    resolution: 0.01\n",
            "    resolution: 0.01\n    sex: " + huge_digits + "\n",
            1,
        )
        huge_sex_src = tmp / "huge-sex.yaml"
        huge_sex_src.write_text(huge_sex)
        huge_sex_out = tmp / "huge-sex.out.yaml"
        rs.main([
            "--group", "G", "--alias", "sampleA", "--purity", "0.5",
            "--scenario-file", str(huge_sex_src), "--output", str(huge_sex_out),
        ])
        assert huge_sex_out.read_text() == huge_sex
        huge_key = CUSTOM_SCENARIO.replace(
            "  normal:\n    resolution: 0.1\n",
            "  normal:\n    resolution: 0.1\n  ? " + huge_digits + "\n  : {}\n",
            1,
        )
        huge_key_src = tmp / "huge-key.yaml"
        huge_key_src.write_text(huge_key)
        try:
            rs.main([
                "--group", "G", "--alias", "sampleA", "--purity", "0.5",
                "--scenario-file", str(huge_key_src),
                "--output", str(tmp / "huge-key.out.yaml"),
            ])
        except SystemExit as exc:
            assert "sample keys" in str(exc), str(exc)
            assert "Exceeds the limit" not in str(exc), str(exc)
        else:
            raise AssertionError("huge explicit sample key was accepted")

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
    print("  render_scenario: byte-identical default; typed-key quoting; YAML styles/malformed validation; copy")


def check_render_scenario_scalar_lexer():
    """S6 regression: the float literal scanner is linear-time and regex-equivalent.

    ``_RUST_FLOAT_RE`` backtracks quadratically on long malformed scalars
    (``"1" * 100000 + "x"`` took ~200s to reject); ``_is_rust_float_literal``
    must reject the same language in linear time. The regex stays as the
    pinned oracle for equivalence.
    """
    import random
    import time

    rs = load_script("render_scenario", "render_scenario.py")

    spot = (
        "", "+", "-", ".", "+.", "1", "1.", ".5", "+.5", "-1.5", "1e5", "1e",
        "1e+", "1.e5", "1.2e-3", "1e5x", "1x", "1.2.3", "e5", "+e5", "0.0",
        "-0", "+0", "00.5", "01", "1٢", "²", ".inf", ".nan", "1_000", "0x10",
        " 1", "1 ", "1e005", "1e999999", "+-1", "1.5e", "1.5e-", "1" * 400,
        "1" * 400 + ".25", "1" * 400 + "x",
    )
    for text in spot:
        scanner = rs._is_rust_float_literal(text)
        oracle = bool(rs._RUST_FLOAT_RE.fullmatch(text))
        assert scanner == oracle, (text, scanner, oracle)

    rng = random.Random(20261223)
    alphabet = "0123456789+-.eExX_"
    fuzz = 0
    for length in range(0, 8):
        for _ in range(2000):
            candidate = "".join(rng.choice(alphabet) for _ in range(length))
            assert rs._is_rust_float_literal(candidate) == bool(
                rs._RUST_FLOAT_RE.fullmatch(candidate)
            ), candidate
            fuzz += 1

    long_malformed = ("1" * 100000 + "x", "1" * 100000 + ".x")
    long_valid = ("1" * 100000, "1" * 100000 + ".5", "1" * 100000 + "e5")
    started = time.perf_counter()
    for text in long_malformed + long_valid:
        rs._resolve_plain_scalar(text)
    elapsed = time.perf_counter() - started
    assert elapsed < 1.0, (
        "long scalars took %.3fs to classify (quadratic float-regex "
        "backtracking reintroduced?)" % elapsed
    )
    # classification itself is unchanged for huge scalars: overflow-to-inf
    # float literals stay "str" (serde falls through to visit_str), malformed
    # ones fail closed — the assertion is that both happen fast
    assert rs._resolve_plain_scalar("1" * 100000 + ".5")[0] == "str"
    assert rs._resolve_plain_scalar("1" * 100000 + "x")[0] == "str"
    assert rs._resolve_plain_scalar("1" * 100000 + ".x")[0] == "str"
    assert rs._resolve_plain_scalar("0.5")[0] == "float"
    print(
        "  render_scenario scalars: linear float lexer matches regex oracle "
        "(%d spot/fuzz cases; 100k-char malformed scalars reject in <1s)"
        % (len(spot) + fuzz)
    )


def check_render_scenario_rule_shell():
    try:
        import tomllib
    except ModuleNotFoundError:  # pragma: no cover - Python < 3.11
        print("  render_scenario rule shell: skipped (tomllib unavailable)")
        return
    data = tomllib.loads((ROOT / "modules" / "calling.oxoflow").read_text())
    rules = {r["name"]: r for r in data["rules"]}
    rule = rules["render_scenario"]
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
        proc = run(
            ["bash", str(script)], cwd=tmp,
            env=dict(os.environ, OXO_SCENARIO_FILE=""),
        )
        assert proc.returncode == 0, proc.stdout + proc.stderr
        text = out.read_text()
        assert "  sampleA:\n" in text and "fraction: 0.2" in text
        assert "--group" not in text and "{config." not in text

        # The same rule validates + copies a configured custom scenario.
        custom = tmp / "custom.yaml"
        custom.write_text(CUSTOM_SCENARIO)
        out2 = tmp / "results" / "scenarios" / "NA12878_group.yaml"
        out2.unlink()
        script2 = tmp / "run_custom.sh"
        script2.write_text(
            "set -euo pipefail\n"
            + shell.replace("{config.group_name}", "NA12878_group")
            .replace("{config.sample_alias}", "sampleA")
            .replace("{config.sample_purity}", "0.5")
            .replace("{config.scenario_file}", str(custom))
            .replace("{output}", str(out2))
            .replace("{log}", str(log))
        )
        proc = run(
            ["bash", str(script2)], cwd=tmp,
            env=dict(os.environ, OXO_SCENARIO_FILE=str(custom)),
        )
        assert proc.returncode == 0, proc.stdout + proc.stderr
        assert out2.read_text() == custom.read_text()
    print("  render_scenario rule shells: default render and custom validate/copy executed")


def _assert_same(actual, expected, label):
    if actual != expected:
        raise AssertionError(f"{label} differs from the prior baseline:\n{actual}\n!=\n{expected}")


def check_report_variables():
    rv = load_script("report_variables", "report_variables.py")

    base_variant = {
        "params": {
            "groups": ["SRR702070_group"],
            "build": "GRCh38",
            "genebe_genome_build": "hg38",
            "event_desc": "Some description.",
            "samples": {
                "columns": ["sample_name", "alias", "group", "platform", "purity", "panel", "umi_read", "umi_len", "datatype", "calling"],
                "data": [["SRR702070", "tumor", "SRR702070_group", "ILLUMINA", 1.0, "", "", "", "dna", "variants"]],
            },
            "group_annotations": {
                "columns": ["group"],
                "data": [["SRR702070_group"]],
                "index": ["group"],
            },
            "labels": {"columns": [], "data": []},
            "variant_oncoprints": [],
        },
        "wildcards": {"event": "some_id", "batch": "all"},
        "input": {
            "calls": ["results/tables/SRR702070_group/SRR702070_group.some_id.variants.postprocessed.fdr-controlled.parquet"],
            "linkouts": "resources/datavzrd/linkouts.js",
            "gene_oncoprint": [],
            "variant_oncoprints": [],
            "oncoprint_sorted_datasets": "results/tables/oncoprints/all.some_id/label_sortings/",
            "color_domains": "results/tables/oncoprints/all.some_id/color-domains.json",
        },
    }
    base_coverage = {
        "params": {"samples": ["SRR702070"]},
        "wildcards": {"group": "SRR702070_group"},
        "input": {"csv": "results/coverage/SRR702070_group.csv"},
    }
    base_fusion = {
        "params": {
            "groups": ["SRR702070_group"],
            "species": "homo_sapiens",
            "samples": {
                "columns": ["sample_name", "alias", "group", "platform", "purity", "panel", "umi_read", "umi_len", "datatype", "calling"],
                "data": [["SRR702070", "tumor", "SRR702070_group", "ILLUMINA", 1.0, "", "", "", "dna", "fusions"]],
            },
            "group_annotations": {
                "columns": ["group"],
                "data": [["SRR702070_group"]],
                "index": ["group"],
            },
            "labels": {"columns": [], "data": []},
        },
        "wildcards": {"event": "some_id", "batch": "all"},
        "input": {
            "fusion_calls": ["results/tables/SRR702070_group/SRR702070_group.some_id.fusions.joined.fdr-controlled.parquet"]
        },
    }

    variant_doc = json.loads((ROOT / "resources" / "datavzrd" / "variant-calls.variables.json").read_text())
    coverage_doc = json.loads((ROOT / "resources" / "datavzrd" / "gene-coverage.variables.json").read_text())
    fusion_doc = json.loads((ROOT / "resources" / "datavzrd" / "fusion-calls.variables.json").read_text())
    _assert_same(rv.render_variables_document(variant_doc, DEFAULTS), base_variant, "variant-calls default render")
    _assert_same(rv.render_variables_document(coverage_doc, DEFAULTS), base_coverage, "gene-coverage default render")
    # The fusion report is gated on calling containing fusions; rendered with
    # that runtime value it matches the prior baseline exactly. Rendering it
    # with workflow-default calling=variants is not a runtime fusion render.
    _assert_same(
        rv.render_variables_document(fusion_doc, dict(DEFAULTS, calling="fusions")),
        base_fusion,
        "fusion-calls render with calling=fusions",
    )
    default_fusion_row = rv.render_variables_document(fusion_doc, DEFAULTS)["params"]["samples"]["data"][0]
    assert default_fusion_row[-1] == "variants", default_fusion_row
    combined_row = rv.render_variables_document(
        fusion_doc, dict(DEFAULTS, calling="variants,fusions")
    )["params"]["samples"]["data"][0]
    assert combined_row[-1] == "variants,fusions", combined_row

    override_meta = dict(
        DEFAULTS,
        sample_id="NA12878",
        group_name="NA12878_group",
        sample_alias="sampleA",
        sample_platform="DNBSEQ",
        sample_purity=0.8,
        umi_read="fq1",
        calling="fusions",
    )
    for label, doc in (
        ("variant", variant_doc),
        ("coverage", coverage_doc),
        ("fusion", fusion_doc),
    ):
        rendered = rv.render_variables_document(doc, override_meta)
        text = json.dumps(rendered)
        assert "__" not in text, f"{label}: unresolved token after override"
        assert "SRR702070" not in text, f"{label}: default id remains after override"
        assert "NA12878_group" in text
        if label != "coverage":
            assert "sampleA" in text
            row = rendered["params"]["samples"]["data"][0]
            assert row[:5] == ["NA12878", "sampleA", "NA12878_group", "DNBSEQ", 0.8], row
            assert row[6:] == ["fq1", "", "dna", "fusions"], row

    incomplete = dict(DEFAULTS)
    incomplete.pop("group_name")
    try:
        rv.render_variables_document(variant_doc, incomplete)
    except ValueError as exc:
        assert "group_name" in str(exc)
    else:
        raise AssertionError("missing metadata key was not rejected")

    try:
        rv.render_variables_document({"b": "literal __BOGUS__"}, DEFAULTS)
    except ValueError as exc:
        assert "__BOGUS__" in str(exc)
    else:
        raise AssertionError("unknown __...__ placeholder was not rejected")
    for bad_purity in (2.5, -1, "nan", "inf"):
        try:
            rv.render_variables_document(
                {"p": "__SAMPLE_PURITY__"}, dict(DEFAULTS, sample_purity=bad_purity)
            )
        except ValueError as exc:
            assert "sample_purity" in str(exc)
        else:
            raise AssertionError(f"out-of-range purity {bad_purity!r} was accepted")
    for bad_value in (
        dict(DEFAULTS, sample_alias="a'b"),
        dict(DEFAULTS, sample_alias="a b"),
        dict(DEFAULTS, umi_read="BX"),
        dict(DEFAULTS, datatype="DNA"),
        dict(DEFAULTS, calling="fusions,variants"),
    ):
        try:
            rv.render_variables_document(variant_doc, bad_value)
        except ValueError:
            pass
        else:
            raise AssertionError(f"invalid metadata accepted by report_variables: {bad_value}")
    assert rv.unresolved_placeholders({"a": "__SAMPLE_ID__", "b": ["x__BOGUS__y"]}) == [
        "__BOGUS__", "__SAMPLE_ID__"
    ]
    # N1: valid metadata containing paired double underscores must not be
    # mistaken for unresolved placeholders when composite templates are filled.
    underscore_meta = dict(
        DEFAULTS,
        sample_id="S__1__2",
        group_name="G__1__2",
        sample_alias="A__BOGUS__2",
        sample_platform="ILLUMINA",
    )
    for label, doc in (
        ("variant", variant_doc),
        ("coverage", coverage_doc),
        ("fusion", fusion_doc),
    ):
        rendered = rv.render_variables_document(doc, underscore_meta)
        text = json.dumps(rendered)
        assert "G__1__2" in text, (label, text)
        if label == "coverage":
            assert "S__1__2" in text, (label, text)
        else:
            assert "A__BOGUS__2" in text, (label, text)
        assert rv.prepare_variables_document(doc, underscore_meta) == rendered
        # R3-3: the pre-rendered no-metadata path must also accept concrete
        # values containing paired underscores.
        assert rv.prepare_variables_document(rendered, None) == rendered
    # Direct datavzrd invocation with the shipped templates and no metadata
    # flags must fail closed instead of emitting __SAMPLE_ID__ strings.
    for doc in (variant_doc, coverage_doc, fusion_doc):
        try:
            rv.prepare_variables_document(doc)
        except ValueError as exc:
            assert "--sample-id" in str(exc) and "__SAMPLE_ID__" in str(exc)
        else:
            raise AssertionError("tokenized variables document passed without metadata")
        assert rv.prepare_variables_document(doc, DEFAULTS) == rv.render_variables_document(doc, DEFAULTS)
    try:
        rv.prepare_variables_document(variant_doc, {"sample_id": "SRR702070"})
    except ValueError as exc:
        assert "missing required key" in str(exc)
    else:
        raise AssertionError("partial metadata flags were accepted")
    concrete = {"params": {"samples": ["SRR702070"]}}
    assert rv.prepare_variables_document(concrete) is concrete
    datavzrd_text = (ROOT / "scripts" / "datavzrd.py").read_text()
    for token in (
        "--sample-id", "--group-name", "--sample-alias", "--sample-platform",
        "--sample-purity", "--umi-read", "--datatype", "--calling",
        "prepare_variables_document", "when none are passed the variables document must",
    ):
        assert token in datavzrd_text, f"datavzrd.py missing {token!r}"
    print("  report_variables: baselines match prior files; override; placeholder/purity/metadata fail-closed; direct datavzrd tokens rejected")


def check_metadata_validation():
    vm = load_script("validate_metadata", "validate_metadata.py")
    base = {
        "sample_id": "SRR702070",
        "group_name": "SRR702070_group",
        "sample_alias": "tumor",
        "sample_platform": "ILLUMINA",
        "sample_purity": 1.0,
        "umi_read": "",
        "datatype": "dna",
        "calling": "variants",
        "population_db_alias": "",
    }
    normalized = vm.validate_metadata(base)
    assert normalized["population_db_alias"] == "tumor"
    override = dict(
        base,
        sample_id="NA12878",
        group_name="NA12878_group",
        sample_alias="sampleA",
        sample_platform="DNBSEQ",
        sample_purity="0.8",
        umi_read="fq1",
        calling="variants,fusions",
        population_db_alias="sampleA",
    )
    normalized = vm.validate_metadata(override)
    assert normalized["sample_purity"] == 0.8
    assert normalized["population_db_alias"] == "sampleA"
    assert vm.validate_metadata(dict(base, population_db_alias="tumor"))["population_db_alias"] == "tumor"
    for umi in ("", "fq1", "fq2", "both"):
        assert vm.validate_metadata(dict(base, umi_read=umi))["umi_read"] == umi
    for platform in ("ILLUMINA", "CAPILLARY", "LS454", "SOLID", "HELICOS",
                     "IONTORRENT", "ONT", "PACBIO", "DNBSEQ", "MGI"):
        assert vm.validate_metadata(dict(base, sample_platform=platform))["sample_platform"] == platform
    # Composite identifiers and numeric aliases stay valid (N1/N3); values
    # starting with '-' are rejected so they never reach argparse/CLI tools (N2).
    assert vm.validate_metadata(dict(base, group_name="G__1__2"))["group_name"] == "G__1__2"
    assert vm.validate_metadata(dict(base, sample_alias="123"))["sample_alias"] == "123"
    assert vm.validate_metadata(dict(base, sample_alias="_x"))["sample_alias"] == "_x"

    bad_cases = [
        ({"sample_id": "a b"}, "sample_id"),
        ({"sample_id": "a'b"}, "sample_id"),
        ({"sample_id": 'a"b'}, "sample_id"),
        ({"sample_id": ""}, "sample_id"),
        ({"sample_id": "a:b"}, "sample_id"),
        ({"group_name": "g/1"}, "group_name"),
        ({"sample_id": "-x"}, "sample_id"),
        ({"sample_id": "--"}, "sample_id"),
        ({"group_name": "-g"}, "group_name"),
        ({"sample_alias": "a'b"}, "sample_alias"),
        ({"sample_alias": "--"}, "sample_alias"),
        ({"sample_platform": "a b"}, "sample_platform"),
        ({"sample_platform": "-p"}, "sample_platform"),
        ({"sample_platform": "UNKNOWN"}, "sample_platform"),
        ({"sample_alias": "normal"}, "sample_alias"),
        ({"sample_purity": 2.0}, "sample_purity"),
        ({"sample_purity": -0.1}, "sample_purity"),
        ({"sample_purity": "nan"}, "sample_purity"),
        ({"sample_purity": "inf"}, "sample_purity"),
        ({"sample_purity": "abc"}, "sample_purity"),
        ({"umi_read": "BX"}, "umi_read"),
        ({"umi_read": "some-umi"}, "umi_read"),
        ({"datatype": "DNA"}, "datatype"),
        ({"calling": "fusions,variants"}, "calling"),
        ({"calling": "all"}, "calling"),
        ({"sample_alias": "sampleA", "population_db_alias": "tumor"}, "population_db_alias"),
    ]
    for patch, field in bad_cases:
        try:
            vm.validate_metadata(dict(base, **patch))
        except vm.MetadataError as exc:
            assert field in str(exc), (field, str(exc))
        else:
            raise AssertionError(f"invalid metadata accepted: {patch}")

    env_vars = dict(
        OXO_SAMPLE_ID="NA12878",
        OXO_GROUP_NAME="NA12878_group",
        OXO_SAMPLE_ALIAS="sampleA",
        OXO_SAMPLE_PLATFORM="DNBSEQ",
        OXO_SAMPLE_PURITY="0.8",
        OXO_UMI_READ="fq1",
        OXO_DATATYPE="dna",
        OXO_CALLING="fusions",
        OXO_POPULATION_DB_ALIAS="",
    )
    env = dict(os.environ, **env_vars)
    proc = run(
        [sys.executable, "-I", str(ROOT / "scripts" / "validate_metadata.py"), "--sample-sheet-json"],
        env=env,
    )
    assert proc.returncode == 0, proc.stderr
    sheet = json.loads(proc.stdout)
    assert sheet["columns"][:5] == ["sample_name", "alias", "group", "platform", "purity"]
    assert sheet["data"] == [["NA12878", "sampleA", "NA12878_group", "DNBSEQ", 0.8, "", "fq1", "", "dna", "fusions"]]
    with tempfile.TemporaryDirectory(prefix="metadata-validate-") as tmp_name:
        out = pathlib.Path(tmp_name) / "summary.json"
        proc = run(
            [sys.executable, "-I", str(ROOT / "scripts" / "validate_metadata.py"), "--output", str(out)],
            env=env,
        )
        assert proc.returncode == 0, proc.stderr
        summary = json.loads(out.read_text())
        assert summary["validated"] is True and summary["population_db_alias"] == "sampleA"
        bad_env = dict(env, OXO_SAMPLE_ALIAS="a'b")
        out_bad = pathlib.Path(tmp_name) / "bad.json"
        proc = run(
            [sys.executable, "-I", str(ROOT / "scripts" / "validate_metadata.py"), "--output", str(out_bad)],
            env=bad_env,
        )
        assert proc.returncode != 0
        assert "sample_alias" in (proc.stdout + proc.stderr)
        assert not out_bad.exists()
    print("  metadata validation: identifiers/enums/purity/population alias fail closed; CLI env modes")


def check_guard_wiring():
    try:
        import tomllib
    except ModuleNotFoundError:  # pragma: no cover - Python < 3.11
        print("  guard wiring: skipped (tomllib unavailable)")
        return
    rules = {}
    for path in sorted((ROOT / "modules").glob("*.oxoflow")):
        data = tomllib.loads(path.read_text())
        for rule in data.get("rules", []):
            rules[rule["name"]] = (path, rule)
    assert "validate_metadata" in rules
    vpath, vrule = rules["validate_metadata"]
    assert vpath.name == "metadata.oxoflow"
    assert "scripts/validate_metadata.py" in vrule["input"]
    for key in (
        "OXO_SAMPLE_ID", "OXO_GROUP_NAME", "OXO_SAMPLE_ALIAS", "OXO_SAMPLE_PLATFORM",
        "OXO_SAMPLE_PURITY", "OXO_UMI_READ", "OXO_DATATYPE", "OXO_CALLING",
        "OXO_POPULATION_DB_ALIAS",
    ):
        assert f"{{config." in vrule["envvars"][key], (key, vrule["envvars"][key])
    for name, (path, rule) in rules.items():
        if name == "validate_metadata":
            continue
        assert "metadata::validate_metadata" in rule.get("depends_on", []), (
            f"{path.name}:{name} does not depend on metadata::validate_metadata"
        )
    scenario_rule = rules["render_scenario"][1]
    assert scenario_rule["input"] == ["scripts/render_scenario.py"]
    assert scenario_rule.get("expand_inputs") == [
        {"pattern": "{scenario_file}", "variables": {"scenario_file": "config.scenario_file"}}
    ]
    assert "--scenario-file=\"$OXO_SCENARIO_FILE\"" in scenario_rule["shell"]
    assert scenario_rule["envvars"]["OXO_SCENARIO_FILE"] == "{config.scenario_file}"
    # Python rules must declare conda environments providing python (and
    # PyYAML for render_scenario); never implicit host python3.
    py_re = re.compile(r"(?<![\w./-])python3?(?![\w./-])")
    for name, (path, rule) in rules.items():
        if not py_re.search(rule.get("shell", "")):
            continue
        env = rule.get("environment") or {}
        conda = env.get("conda", "")
        assert conda and (ROOT / conda).is_file(), (
            f"{path.name}:{name} runs python/python3 without a conda env spec"
        )
        deps = (ROOT / conda).read_text()
        assert re.search(r"(?m)^\s*-\s*(?:conda-forge::)?python=[^\s#]+", deps), (
            f"{name}: {conda} does not pin python"
        )
        if name == "render_scenario":
            assert re.search(r"(?m)^\s*-\s*(?:conda-forge::)?pyyaml=[^\s#]+", deps), (
                f"{name}: {conda} does not pin pyyaml"
            )
    assert vrule.get("environment", {}).get("conda") == "envs/python.yaml"
    assert scenario_rule.get("environment", {}).get("conda") == "envs/python.yaml"
    assert "render_scenario_custom" not in rules
    # N5: no rule declares an empty input path (engine keeps it in plan inputs
    # and lint warns W020); render_scenario uses input + expand_inputs instead.
    for name, (path, rule) in rules.items():
        for item in rule.get("input", []):
            assert item != "", f"{path.name}:{name} declares an empty input path"
    pop_shell = rules["population_filter_variants"][1]["shell"]
    assert 'pop_db_alias="{config.population_db_alias}"' in pop_shell
    assert '[ -n "$pop_db_alias" ] || pop_db_alias="{config.sample_alias}"' in pop_shell
    assert 'bcftools view --samples "$pop_db_alias"' in pop_shell
    assert "--samples {config.population_db_alias}" not in pop_shell
    for qc_rule, script in (
        ("somalier_groups", "scripts/somalier_groups.py"),
        ("plot_putative_sample_swaps", "scripts/plot_putative_sample_swaps.py"),
    ):
        rule = rules[qc_rule][1]
        assert "--samples-from-env" in rule["shell"]
        assert "--samples '{" not in rule["shell"]
        assert "OXO_SAMPLE_ID" in rule["envvars"]
        assert script in rule["input"]
        assert "scripts/validate_metadata.py" in rule["input"]
    # N7: report rules declare the datavzrd/report-variables/validator scripts.
    for report_rule in ("datavzrd_variants_calls", "datavzrd_coverage", "datavzrd_fusion_calls"):
        rule = rules[report_rule][1]
        for script in ("scripts/datavzrd.py", "scripts/report_variables.py", "scripts/validate_metadata.py"):
            assert script in rule["input"], (report_rule, script)
    # UMI port limitation must stay truthful: no fastp UMI extraction wired.
    for fastp_rule in ("fastp_pe", "fastp_se"):
        assert "--umi" not in rules[fastp_rule][1]["shell"]
    assert "--BARCODE_TAG BX" in rules["mark_duplicates_umi"][1]["shell"]
    # N8: direct metadata CLI option values are quoted. Path/JSON contexts
    # (e.g. FORMAT['AF']['alias'] or --groups JSON) rely on the validated
    # identifier contract; the engine validator is the safety boundary.
    all_shells = {name: rule["shell"] for name, (_, rule) in rules.items()}
    direct_unquoted = re.compile(
        r"--[A-Za-z0-9_-]+\s+\{config\.(?:sample_id|group_name|sample_alias|"
        r"sample_platform|sample_purity|umi_read|datatype|calling)\}"
    )
    for name, sh in all_shells.items():
        match = direct_unquoted.search(sh)
        assert match is None, (name, match.group(0))
    for needle in (
        "--obs {config.sample_alias}=",
        "--vcf-tumor-id {config.sample_alias}",
        "--tumor-id {config.group_name}_{config.sample_alias}",
        "--sample-alias {config.sample_alias}",
        "--group {config.group_name}",
        "--sample {config.sample_alias}",
        "--filename {config.group_name}",
    ):
        offenders = [name for name, sh in all_shells.items() if needle in sh]
        assert not offenders, (needle, offenders)
    assert '--obs "{config.sample_alias}=' in rules["varlociraptor_call_freebayes"][1]["shell"]
    assert '--vcf-tumor-id "{config.sample_alias}"' in rules["group_vcf_to_maf_variants"][1]["shell"]
    assert '--sample-alias "{config.sample_alias}"' in rules["create_mutational_context_file"][1]["shell"]
    assert '--sample "{config.sample_alias}"' in rules["estimate_mutational_burden_curve"][1]["shell"]
    assert '--filename "{config.group_name}"' in rules["multiqc"][1]["shell"]
    main_text = (ROOT / "main.oxoflow").read_text()
    assert 'population_db_alias = ""' in main_text
    assert 'population_db_alias = "tumor"' not in main_text
    assert "umi_read" in main_text and "fq1" in main_text
    readme = (ROOT / "README.md").read_text()
    assert "umi_read=BX" not in readme
    assert "default scenario expects `tumor`" not in readme
    assert "envs/python.yaml" in readme and "PyYAML" in readme
    assert "Host Python 3" not in readme
    assert "scenario validation on every run" in readme
    assert "no fastp UMI extraction" in readme
    assert "population_db_alias` empty follows" in readme
    assert "somatic_tumor_low" in readme and "sample keys must be exactly" in readme
    assert "`oxo-flow dry-run` only previews the plan" in readme
    assert "prior baseline render corresponds to" in readme
    assert "^[A-Za-z0-9_][A-Za-z0-9_-]*$" in readme
    assert "`samples.schema.yaml` platform enum" in readme
    assert "calling::render_scenario_default" not in readme  # single rule contract
    assert "calling::render_scenario" in readme
    assert "oxo-flow >= 0.17.0" in readme
    assert "oxo-flow >= 0.12.0" not in readme
    assert "conservative Varlociraptor preflight" in readme
    assert "merge keys (`<<`), UTF-8 BOMs and duplicate" in readme
    assert "Explicit `null` is accepted" in readme
    assert "merge keys ... are accepted" not in readme
    assert "formula.pest" in readme and "literal `l2fc(` prefix" in readme
    assert "Scalar forms follow serde_yaml 0.8.26" in readme
    assert "Explicit YAML scalar tags" in readme
    assert "Shared inline" in readme and "cyclic mappings" in readme
    assert "maximum nesting depth of 10" in readme
    assert "plain empty value" in readme
    assert "0x+10" in readme and "u128/i128-only" in readme
    assert "embedded spaces or comments" in readme
    assert "port constraint" in readme
    metadata = json.loads((ROOT / "metadata.json").read_text())
    assert metadata["installation"]["engine"].startswith("oxo-flow >= 0.17.0")
    assert "PyYAML for scenario validation on every run, default and custom" in " ".join(
        metadata["installation"]["requirements"]
    )
    assert "envs/python.yaml" in " ".join(metadata["installation"]["requirements"])
    assert 'min_version = "0.17.0"' in main_text
    print("  guard wiring: validator dependency on every rule; safe JSON/quoted metadata; docs aligned")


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
    check_render_scenario_scalar_lexer()
    check_render_scenario_rule_shell()
    check_report_variables()
    check_metadata_validation()
    check_guard_wiring()
    print("PASS: sample/group parameterization checks")
    return 0


if __name__ == "__main__":
    sys.exit(main())
