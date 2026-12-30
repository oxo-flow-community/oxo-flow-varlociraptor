#!/usr/bin/env python3
"""Static hardening contract for the audited varlociraptor rule modules.

The 2026-12-30 audit found many gated/secondary rule shells without strict
mode and several strict shells with rerun or scratch hazards.  This checker
verifies that every rule in the 12 audited modules now:

  * runs under `set -euo pipefail` with no masked failure (`|| true`, trailing
    unchecked touch, or unguarded tool output),
  * guards input/output collisions and removes rule-scoped stale declared
    outputs before running,
  * uses per-rule scratch under `${TMPDIR:-/tmp}` with an EXIT trap (ties are
    never written beside inputs),
  * validates outputs fail-closed (size/header/magic/marker) and stages the
    publish with `mv -f` where the tool does not own a fixed prefix/dir,
  * carries the explicit regression fixes (PAR1/VCF header checks, staged
    indexes, samtools sort `-T`, arriba help probe, STAR/testcase marker
    validation).

Run with `--root <dir>` for mutation self-tests.
"""
import argparse
import pathlib
import re
import sys

try:
    import tomllib
except ModuleNotFoundError:  # pragma: no cover
    print("gated hardening: tomllib unavailable (need Python >= 3.11)")
    sys.exit(1)

DEFAULT_ROOT = pathlib.Path(__file__).resolve().parent.parent

MODULES = [
    "fusion.oxoflow",
    "consensus.oxoflow",
    "primers.oxoflow",
    "population.oxoflow",
    "testcase.oxoflow",
    "table.oxoflow",
    "maf.oxoflow",
    "mapping_bwa.oxoflow",
    "metadata.oxoflow",
    "plugins.oxoflow",
    "qc.oxoflow",
    "calling.oxoflow",
]

# The exact 38 rules that lacked `set -euo pipefail` before this hardening.
BASELINE_NONSTRICT = {
    "fusion.oxoflow": [
        "annotate_exons", "convert_fusions",
        "bcf_index_arriba_candidates", "bcftools_concat_candidates",
    ],
    "consensus.oxoflow": ["bam_index_consensus"],
    "primers.oxoflow": [
        "assign_primers", "filter_primerless_reads", "bam_index_trimmed",
    ],
    "population.oxoflow": [
        "clean_population_db", "gather_annotated_calls", "annotated_index",
        "bcf_index_cleaned_db", "bcf_index_population_filtered",
        "population_db_update",
    ],
    "testcase.oxoflow": [
        "gather_observations_freebayes", "gather_observations_delly",
    ],
    "table.oxoflow": ["vembrane_table", "vembrane_table_fusions"],
    "maf.oxoflow": [
        "group_bcf_to_vcf_variants", "group_bcf_to_vcf_fusions",
    ],
    "mapping_bwa.oxoflow": ["bwa_index"],
    "metadata.oxoflow": [],
    "plugins.oxoflow": [],
    "qc.oxoflow": [
        "samtools_idxstats", "samtools_stats", "somalier_find_sites",
        "somalier_extract", "somalier_groups", "somalier_relate",
        "plot_putative_sample_swaps",
    ],
    "calling.oxoflow": [
        "varlociraptor_alignment_properties",
        "varlociraptor_preprocess_freebayes",
        "varlociraptor_preprocess_freebayes_atomized",
        "varlociraptor_preprocess_delly",
        "bcf_index_freebayes", "bcf_index_delly", "bcftools_concat",
        "varlociraptor_preprocess_arriba", "bcf_index_arriba",
        "bcftools_concat_fusions",
    ],
}

EXPECTED_TOTAL = 77
EXPECTED_NONSTRICT = 38

# Rules whose tool owns a directory/fixed prefix or creates an index beside
# the BAM; their outputs are validated in place rather than staged+mv.
NON_STAGED_ALLOWED = {
    "fusion.oxoflow:star_index",
    "consensus.oxoflow:calc_consensus_reads",
    "consensus.oxoflow:calc_consensus_reads_primers",
    "consensus.oxoflow:recalibrate_base_qualities_consensus",
    "consensus.oxoflow:apply_bqsr_consensus",
    "testcase.oxoflow:testcase_freebayes",
    "testcase.oxoflow:testcase_delly",
    "mapping_bwa.oxoflow:bwa_index",
    "qc.oxoflow:multiqc",
}

# Marker outputs use touch + test -f; every other shell must not create
# trailing touch markers.
MARKER_RULES = {
    "fusion.oxoflow:star_index",
    "testcase.oxoflow:testcase_freebayes",
    "testcase.oxoflow:testcase_delly",
}

# Rules with no declared input in the module metadata.
INPUTLESS_RULES = {
    "population.oxoflow:clean_population_db",  # reads config population_db_path
    "plugins.oxoflow:download_cadd_scores_for_vep",
}

INDEX_BCFTOOLS = {
    "fusion.oxoflow:bcf_index_arriba_candidates",
    "population.oxoflow:annotated_index",
    "population.oxoflow:bcf_index_cleaned_db",
    "population.oxoflow:bcf_index_population_filtered",
    "calling.oxoflow:bcf_index_freebayes",
    "calling.oxoflow:bcf_index_delly",
    "calling.oxoflow:bcf_index_arriba",
}

INDEX_SAMTOOLS = {
    "consensus.oxoflow:bam_index_consensus",
    "primers.oxoflow:bam_index_trimmed",
}

VCF_HEADER_RULES = {
    "fusion.oxoflow:convert_fusions",
    "maf.oxoflow:group_bcf_to_vcf_variants",
    "maf.oxoflow:group_bcf_to_vcf_fusions",
}

PARQUET_RULES = {
    "table.oxoflow:vembrane_table",
    "table.oxoflow:vembrane_table_fusions",
}


def tokens(prefix, values):
    if len(values) == 1:
        return [f"{{{prefix}}}", f"{{{prefix}[0]}}"]
    return [f"{{{prefix}[{i}]}}" for i in range(len(values))]


def check(root):
    errors = []
    totals = {}
    baseline_seen = set()

    for module in MODULES:
        path = root / "modules" / module
        if not path.exists():
            errors.append(f"missing module {module}")
            continue
        try:
            data = tomllib.loads(path.read_text())
        except Exception as exc:  # noqa: BLE001
            errors.append(f"{module}: TOML parse failed: {exc}")
            continue
        rules = data.get("rules", [])
        totals[module] = len(rules)
        names = {r["name"] for r in rules}
        for name in BASELINE_NONSTRICT.get(module, []):
            if name in names:
                baseline_seen.add(f"{module}:{name}")
            else:
                errors.append(f"{module}:{name}: baseline non-strict rule missing")
        for rule in rules:
            name = rule["name"]
            key = f"{module}:{name}"
            sh = rule.get("shell", "")
            if not sh.strip():
                errors.append(f"{key}: empty shell")
                continue

            def err(msg):
                errors.append(f"{key}: {msg}")

            if "set -euo pipefail" not in sh:
                err("missing set -euo pipefail")
            for masked in ("|| true", "|| :", "; true", "&& true"):
                if masked in sh:
                    err(f"masked failure pattern remains: {masked}")

            # Stale-output clearing and input/output collision guard.
            if "refusing to overwrite input" not in sh:
                if key not in INPUTLESS_RULES:
                    err("missing input/output collision guard")
                elif "outs=(" not in sh:
                    err("missing outputs array for stale-output clearing")
            if "rm -f " not in sh:
                err("missing rule-scoped stale output clearing (rm -f)")
            else:
                rm_lines = [ln for ln in sh.splitlines() if "rm -f " in ln]
                rm_text = "\n".join(rm_lines)
                outs = rule.get("output", [])
                for tok in tokens("output", outs):
                    if tok.startswith("{output}") or tok.startswith("{output["):
                        # For a single output either form satisfies; for multiple
                        # every indexed form is needed.
                        if len(outs) == 1:
                            if "{output}" not in rm_text and "{output[0]}" not in rm_text:
                                err("rm -f does not clear the declared output placeholder")
                        elif tok not in rm_text:
                            err(f"rm -f does not clear declared output {tok}")
                if len(outs) > 1:
                    for i in range(len(outs)):
                        if f"{{output[{i}]}}" not in rm_text:
                            err(f"rm -f does not clear declared output[{i}]")

            # Scratch isolation.
            if "mktemp" not in sh:
                err("missing per-rule scratch (mktemp -d)")
            else:
                if "mktemp -d)" in sh or re.search(r"mktemp[^\n]*\s-d\s*\)", sh):
                    err("bare `mktemp -d)` scratch outside ${TMPDIR:-/tmp}")
                if 'mktemp -d "${TMPDIR:-/tmp}/oxo-' not in sh:
                    err("mktemp scratch must use ${TMPDIR:-/tmp}/oxo-<rule>-XXXXXX")
                # Function-form cleanup trap is used consistently across all
                # scoped shells. oxo-flow v0.35.0 accepts the raw single-quoted
                # `trap 'rm -rf "$tmpdir"' EXIT` form (see its security tests),
                # but its validator checks the conda-wrapped command, where
                # shell escaping turns that trap into `'\''...'\''` and makes
                # the recursive-deletion parser fail closed ("unparseable
                # recursive deletion"). oxo-flow v0.38.1 validates the
                # unwrapped user command (#1603) and accepts both forms; the
                # function form passes both engines.
                if 'cleanup() { rm -rf "$tmpdir"; }' not in sh or "trap cleanup EXIT" not in sh:
                    err("missing EXIT trap cleaning $tmpdir")
            if '${TMPDIR:-/tmp}' not in sh:
                err("scratch does not honor ${TMPDIR:-/tmp}")

            # Fail-closed validation + marker/touch discipline.
            if "test -s " not in sh and "test -f " not in sh:
                err("missing fail-closed output validation (test -s/test -f)")
            touch_lines = [ln for ln in sh.splitlines() if ln.strip().startswith("touch ")]
            if touch_lines and key not in MARKER_RULES:
                err(f"unexpected touch marker creation: {touch_lines[0].strip()}")
            if key in MARKER_RULES:
                if "test -f " not in sh:
                    err("marker output must be validated with test -f")
            else:
                if any("touch " in ln for ln in sh.splitlines()):
                    err("rule should not create touch markers")

            # Guarded publish: staged outputs move into place.
            if key not in NON_STAGED_ALLOWED:
                if "mv -f " not in sh and 'mv "' not in sh:
                    err("missing guarded atomic publish (mv -f from staged output)")

            # Explicit regression checks.
            if key in VCF_HEADER_RULES:
                if "##fileformat=VCF" not in sh or "grep -q" not in sh:
                    err("missing fail-closed VCF header validation")
            if key in PARQUET_RULES:
                if "head -c 4" not in sh or '= "PAR1"' not in sh:
                    err("missing fail-closed parquet PAR1 magic validation")
            if key in INDEX_BCFTOOLS:
                if "bcftools index -f -o " not in sh:
                    err("bcftools index must write a staged index via -o")
                if "idx_tmp" not in sh:
                    err("bcftools index output not staged")
            if key in INDEX_SAMTOOLS:
                if "samtools index" not in sh or "idx_tmp" not in sh:
                    err("samtools index output not staged via idx_tmp")
            if key == "mapping_bwa.oxoflow:bwa_index":
                if "bwa index -p resources/genome.dna.homo_sapiens.GRCh38.111.fasta " not in sh:
                    err("bwa index prefix changed")
                if "input fasta missing or empty" not in sh:
                    err("bwa_index lacks input fasta validation")
                if 'if ! TMPDIR="$tmpdir" bwa index' not in sh or "removed partial outputs" not in sh:
                    err("bwa_index must clean partial outputs when bwa index fails")
            if key == "population.oxoflow:clean_population_db":
                if '"{config.population_db_path}"' not in sh:
                    err("clean_population_db must compare/read configured db path")
                if '[ -s "{config.population_db_path}" ]' not in sh:
                    err("clean_population_db lacks input db validation")
            if key == "population.oxoflow:population_db_update":
                if "ins=({input[0]} {input[2]})" not in sh:
                    err("population_db_update must guard both merged inputs")
            if key == "consensus.oxoflow:apply_bqsr_consensus":
                if "test -s {output[1]}" not in sh or "produced incomplete outputs" not in sh:
                    err("apply_bqsr_consensus must validate the declared .bai output")
            if key == "fusion.oxoflow:arriba":
                if "if ! arriba_help=$(arriba -h 2>&1); then" not in sh:
                    err("arriba help probe must fail closed without || true")
                if "|| true" in sh:
                    err("arriba help probe still masks failure")
            if key == "fusion.oxoflow:star_index":
                if "test -s resources/star_genome/Genome" not in sh:
                    err("star_index must validate STAR genome output before marker touch")
                if "test -f resources/star_genome/.genome_complete" not in sh:
                    err("star_index marker check changed")
                if 'rm -rf "$star_dir"' not in sh or "refusing to clear STAR genome directory containing input" not in sh:
                    err("star_index must clear the rule-scoped STAR genome directory with an input guard")
                if "for f in SA SAindex genomeParameters.txt; do" not in sh:
                    err("star_index must validate freshly generated SA/SAindex/genomeParameters.txt")
            if key in ("testcase.oxoflow:testcase_freebayes", "testcase.oxoflow:testcase_delly"):
                if 'find "$testcase_dir" -mindepth 1' not in sh:
                    err("testcase marker must be backed by non-marker output files")
                if "test -f {output[0]}" not in sh:
                    err("testcase marker check changed")
                if ('rm -rf "$testcase_dir"\nmkdir -p "$testcase_dir"' not in sh
                        or "refusing to clear testcase directory containing input" not in sh
                        or "refusing to clear unexpected testcase directory" not in sh):
                    err("testcase output directory is not cleared before rerun with scope/input guards")
                if "for f in testcase.yaml candidates.vcf ref.fa scenario.yaml {config.sample_alias}.bam; do" not in sh:
                    err("testcase expected per-locus output files are not validated")
                if "grep -q '^##fileformat=VCF' \"$testcase_dir/candidates.vcf\"" not in sh:
                    err("testcase candidates.vcf header validation missing")
            if key in ("primers.oxoflow:primer_to_bed", "primers.oxoflow:primer_to_bed_paired"):
                if 'samtools sort -n -T "$tmpdir/sort"' not in sh:
                    err("primer_to_bed must isolate samtools sort scratch with -T")
            if key == "consensus.oxoflow:merge_consensus_reads":
                if 'samtools merge --threads 7 -o "$out_tmp"' not in sh:
                    err("merge_consensus_reads must stage merge output")
            if key == "qc.oxoflow:multiqc":
                if "multiqc --force " not in sh:
                    err("multiqc --force overwrite flag missing")
            if key == "population.oxoflow:population_filter_variants":
                if "bcftools view --samples \"$pop_db_alias\"" not in sh:
                    err("population_filter_variants sample filter changed")
            if key in ("qc.oxoflow:somalier_groups", "qc.oxoflow:plot_putative_sample_swaps"):
                if "--samples-from-env" not in sh:
                    err("--samples-from-env invocation changed")
            if key in ("calling.oxoflow:varlociraptor_preprocess_freebayes",
                       "calling.oxoflow:varlociraptor_preprocess_freebayes_atomized",
                       "calling.oxoflow:varlociraptor_preprocess_delly",
                       "calling.oxoflow:varlociraptor_preprocess_arriba"):
                if '--output "$out_tmp"' not in sh:
                    err("varlociraptor preprocess must stage --output")

    if len(baseline_seen) != EXPECTED_NONSTRICT:
        errors.append(
            f"expected {EXPECTED_NONSTRICT} baseline non-strict rules, saw {len(baseline_seen)}"
        )
    total = sum(totals.values())
    if total != EXPECTED_TOTAL:
        errors.append(f"expected {EXPECTED_TOTAL} rules in audited modules, found {total}")

    return errors, totals


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=pathlib.Path, default=DEFAULT_ROOT)
    args = ap.parse_args()
    errors, totals = check(args.root)
    if errors:
        print("gated shell hardening: FAILED")
        for e in errors:
            print(f"  - {e}")
        return 1
    print(
        "gated shell hardening: "
        f"{sum(totals.values())} rules across {len(totals)} modules strict, "
        f"guarded, scratch-isolated, validated; baseline {EXPECTED_NONSTRICT} "
        "non-strict rules hardened + 39 strict hazard shells fixed OK"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
