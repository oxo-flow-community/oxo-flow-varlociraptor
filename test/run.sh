#!/usr/bin/env bash
# Acceptance test for the oxo-flow-varlociraptor port.
# Usage: ./test/run.sh            (uses ./main.oxoflow)
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}

echo "==> validate"
"$OXO" validate main.oxoflow

echo "==> lint (warnings are acceptable, errors are not; no empty input paths)"
"$OXO" lint main.oxoflow 2>&1 | tee /tmp/oxo-lint-$$.txt
if grep -qF "input file ''" /tmp/oxo-lint-$$.txt; then
    echo "lint reports an empty input path (W020)"
    exit 1
fi

echo "==> dry-run with default config"
# oxo-flow v0.11.0 prints the plan to stderr; capture both streams
# Engine headline wording changed in oxo-flow 0.20.1 (Traitome/oxo-flow#432):
# the old "DAG: (dry-run) N rules would execute" became
# "Plan: would run: N | skip: M | completed: K". Accept either so CI passes
# with both the latest release and older pins.
"$OXO" dry-run main.oxoflow --samples first:1 > /tmp/oxo-dryrun-$$.txt 2>&1
grep -qE "would (execute|run)" /tmp/oxo-dryrun-$$.txt

echo "==> debug: expanded commands contain no literal {wildcards} ({log} stays literal)"
"$OXO" debug main.oxoflow > /tmp/oxo-debug-$$.txt 2>&1
if grep -qE '\{(config\.|sample\}|group\}|input\[|output\[|threads\}|memory\})' /tmp/oxo-debug-$$.txt; then
    echo "unexpanded wildcards in debug output"
    exit 1
fi
echo "  no unexpanded wildcards"

echo "==> default filter/FDR config (upstream v6.13.0)"
# Upstream #490: the default candidate filter keeps HIGH as well as MODERATE.
# Both caller filters must expand to the configured vembrane expression.
[ "$(grep -cF "vembrane filter \"ANN['IMPACT'] in ['MODERATE', 'HIGH']\"" /tmp/oxo-debug-$$.txt)" -eq 2 ] \
    || { echo "default candidate filter does not keep HIGH impact variants"; exit 1; }
# Upstream v6.13.0 dropped `present` from the default FDR events and added the
# optional --as-artifact switch; neither appears in the default commands.
# Debug renders all 9 control_fdr templates (8 default-path types plus the
# gated fusions BND rule); the default plan schedules exactly the 8.
[ "$(grep -cF -- "--events somatic_tumor_high somatic_tumor_medium --fdr 0.05" /tmp/oxo-debug-$$.txt)" -eq 9 ] \
    || { echo "default FDR events are not somatic_tumor_high somatic_tumor_medium"; exit 1; }
[ "$(grep -cE '^  [0-9]+\. filtering::control_fdr_[A-Z]+  \[run' /tmp/oxo-dryrun-$$.txt)" -eq 8 ] \
    || { echo "default plan does not schedule 8 FDR control rules"; exit 1; }
if grep -qE -- "--events [^ ]*present" /tmp/oxo-debug-$$.txt; then
    echo "default FDR events still include present"; exit 1
fi
if grep -qE 'as_artifact="--as-artifact [^" ]+' /tmp/oxo-debug-$$.txt; then
    echo "default FDR controls unexpectedly pass --as-artifact"; exit 1
fi
echo "  candidate filter keeps MODERATE+HIGH; FDR events high+medium, no present"

echo "==> delly excluded-regions override: empty keeps pinned download, local path copies"
# Default: the resumable fail-closed helper fetches the file from the pinned
# delly commit (curl --fail inside download_retry), with no proxy fallback.
grep -qF 'source scripts/download_helpers.sh' /tmp/oxo-debug-$$.txt \
    || { echo "default delly rule: download helper not sourced"; exit 1; }
grep -qF 'download_retry results/regions/human.hg38.delly_excluded.bed https://raw.githubusercontent.com/dellytools/delly/c985b9fc51de8dcd058cc053c564b5de9fe912a6/excludeTemplates/human.hg38.excl.tsv' /tmp/oxo-debug-$$.txt \
    || { echo "default delly rule: pinned download_retry command missing"; exit 1; }
[ "$(grep -cF 'download_retry results/regions/human.hg38.delly_excluded.bed https://' /tmp/oxo-debug-$$.txt)" -eq 1 ] \
    || { echo "default delly rule: unexpected fallback download command present"; exit 1; }
if grep -qF '{config.sample_id}' /tmp/oxo-debug-$$.txt; then
    echo "debug output: unexpanded sample placeholder"; exit 1
fi
# Override: a local path copies to the same declared output (no network).
sed -e 's|^delly_excluded_regions = ""$|delly_excluded_regions = "/staged/human.hg38.excl.tsv"|' \
    main.oxoflow > .delly-test-tmp.oxoflow
grep -q '^delly_excluded_regions = "/staged/human.hg38.excl.tsv"$' .delly-test-tmp.oxoflow
trap 'rm -f .delly-test-tmp.oxoflow' EXIT
"$OXO" debug .delly-test-tmp.oxoflow > /tmp/oxo-debug-delly-$$.txt 2>&1
grep -qF 'cp -f "/staged/human.hg38.excl.tsv" results/regions/human.hg38.delly_excluded.bed' /tmp/oxo-debug-delly-$$.txt \
    || { echo "delly override: copy command not expanded"; exit 1; }
rm -f .delly-test-tmp.oxoflow
trap - EXIT
echo "  empty = fail-closed download_retry; local path = cp to the same output"

echo "==> pangenome autoindex memory target: empty omits -M, value splices -M before positionals"
# Default: the expanded autoindex shell keeps the upstream vg invocation and
# only builds the -M flag when the config value is non-empty.
grep -qF 'autoindex_mem=""' /tmp/oxo-debug-$$.txt \
    || { echo "default autoindex rule: empty autoindex_mem not found"; exit 1; }
grep -qF 'if [ -n "" ]; then' /tmp/oxo-debug-$$.txt \
    || { echo "default autoindex rule: empty memory guard not found"; exit 1; }
grep -qF 'vg autoindex --workflow sr-giraffe --workflow lr-giraffe --threads 24' /tmp/oxo-debug-$$.txt \
    || { echo "default autoindex rule: upstream vg autoindex command missing"; exit 1; }
if grep -qF 'autoindex_mem="-M 60G"' /tmp/oxo-debug-$$.txt; then
    echo "default autoindex rule: 60G flag unexpectedly present"; exit 1
fi
# Override: a memory target splices -M <value> before the positional args.
sed -e 's|^pangenome_autoindex_mem = ""$|pangenome_autoindex_mem = "60G"|' \
    main.oxoflow > .autoindex-mem-test-tmp.oxoflow
grep -q '^pangenome_autoindex_mem = "60G"$' .autoindex-mem-test-tmp.oxoflow
trap 'rm -f .autoindex-mem-test-tmp.oxoflow' EXIT
"$OXO" debug .autoindex-mem-test-tmp.oxoflow > /tmp/oxo-debug-autoindex-mem-$$.txt 2>&1
grep -qF 'autoindex_mem="-M 60G"' /tmp/oxo-debug-autoindex-mem-$$.txt \
    || { echo "autoindex memory override: -M 60G not expanded"; exit 1; }
grep -qF '$autoindex_mem resources/pangenome.homo_sapiens.GRCh38.dist' /tmp/oxo-debug-autoindex-mem-$$.txt \
    || { echo "autoindex memory override: flag is not ahead of positional args"; exit 1; }
rm -f .autoindex-mem-test-tmp.oxoflow
trap - EXIT
echo "  empty omits -M; 60G passes -M 60G before positional args"

echo "==> datavzrd spells dir: empty keeps online fetch; path passed to all report rules"
grep -qF 'datavzrd_spells_dir = ""' main.oxoflow \
    || { echo "datavzrd_spells_dir config key missing"; exit 1; }
# All 3 datavzrd report rule shells (variants, coverage, and the gated
# fusions rule) pass the configured spells dir.
[ "$(grep -cF -- '--spells-dir "{config.datavzrd_spells_dir}"' modules/report.oxoflow)" -eq 3 ] \
    || { echo "datavzrd rules: --spells-dir missing from a report rule"; exit 1; }
# Debug renders all 3 report rules (the gated fusions rule is when-skipped in
# the default plan); each receives the empty default value, so
# scripts/datavzrd.py leaves the rendered YAML untouched (online spells).
[ "$(grep -cF -- '--spells-dir ""' /tmp/oxo-debug-$$.txt)" -eq 3 ] \
    || { echo "default datavzrd rules: --spells-dir empty not passed"; exit 1; }
# Override: a staged spells directory is threaded into the datavzrd rules.
sed -e 's|^datavzrd_spells_dir = ""$|datavzrd_spells_dir = "/staged/datavzrd_spells"|' \
    main.oxoflow > .spells-test-tmp.oxoflow
grep -q '^datavzrd_spells_dir = "/staged/datavzrd_spells"$' .spells-test-tmp.oxoflow
trap 'rm -f .spells-test-tmp.oxoflow' EXIT
"$OXO" debug .spells-test-tmp.oxoflow > /tmp/oxo-debug-spells-$$.txt 2>&1
[ "$(grep -cF -- '--spells-dir "/staged/datavzrd_spells"' /tmp/oxo-debug-spells-$$.txt)" -eq 3 ] \
    || { echo "datavzrd spells dir override: --spells-dir not expanded in report rules"; exit 1; }
rm -f .spells-test-tmp.oxoflow
trap - EXIT
echo "  default passes empty; /staged/datavzrd_spells expands in datavzrd report rules"

echo "==> datavzrd spell url rewrite semantics (writes spell urls to local spell.yaml)"
python3 -I test/check_datavzrd_spells.py

echo "==> pangenome autoindex gate: default lists rule; pre-staged index skips it"
# Default plan: ref::pangenome_autoindex is scheduled (state may be run or
# skip when the five indexed outputs already exist on disk).
grep -qE "^  [0-9]+\. ref::pangenome_autoindex  \[" /tmp/oxo-dryrun-$$.txt \
    || { echo "default plan: ref::pangenome_autoindex missing"; exit 1; }
# Gated: skip_pangenome_autoindex = true removes the rule while
# mapping::map_reads_vg still consumes the five files as resources/ inputs.
# In a clean checkout create nonempty scratch placeholders so the staged
# inputs exist; only placeholders created here are removed afterwards.
autoindex_cleanup() {
    rm -f .autoindex-gate-test-tmp.oxoflow
    for f in $autoindex_created; do rm -f "$f"; done
}
autoindex_created=""
trap autoindex_cleanup EXIT
for f in \
    resources/pangenome.homo_sapiens.GRCh38.dist \
    resources/pangenome.homo_sapiens.GRCh38.shortread.withzip.min \
    resources/pangenome.homo_sapiens.GRCh38.longread.withzip.min \
    resources/pangenome.homo_sapiens.GRCh38.shortread.zipcodes \
    resources/pangenome.homo_sapiens.GRCh38.longread.zipcodes; do
    if [ ! -e "$f" ]; then
        printf 'placeholder-for-dryrun-input-check\n' > "$f"
        autoindex_created="$autoindex_created $f"
    fi
done
sed -e 's/^skip_pangenome_autoindex = false$/skip_pangenome_autoindex = true/' \
    main.oxoflow > .autoindex-gate-test-tmp.oxoflow
grep -q '^skip_pangenome_autoindex = true$' .autoindex-gate-test-tmp.oxoflow
"$OXO" dry-run .autoindex-gate-test-tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-autoindex-gate-$$.txt 2>&1
if grep -qE "^  [0-9]+\. ref::pangenome_autoindex  \[" /tmp/oxo-dryrun-autoindex-gate-$$.txt; then
    echo "autoindex gate: ref::pangenome_autoindex unexpectedly scheduled"; exit 1
fi
grep -qE "^  [0-9]+\. mapping::map_reads_vg[^ ]*  \[run" /tmp/oxo-dryrun-autoindex-gate-$$.txt \
    || { echo "autoindex gate: mapping::map_reads_vg not scheduled"; exit 1; }
# oxo-flow 0.38 dropped the per-rule "input ✓:" text lines from dry-run;
# the JSON plan keeps the expanded input list. Prefer JSON when available and
# fall back to the older text lines for pinned engines.
if "$OXO" dry-run .autoindex-gate-test-tmp.oxoflow --samples first:1 --json \
    > /tmp/oxo-dryrun-autoindex-gate-$$.json 2>/dev/null; then
    python3 - /tmp/oxo-dryrun-autoindex-gate-$$.json <<'PY'
import json, sys
plan = json.load(open(sys.argv[1]))["plan"]
rule = next((p for p in plan if p["name"] == "mapping::map_reads_vg"), None)
if rule is None or rule["status"] != "run":
    sys.exit("autoindex gate JSON: mapping::map_reads_vg not runnable")
want = [
    "resources/pangenome.homo_sapiens.GRCh38.dist",
    "resources/pangenome.homo_sapiens.GRCh38.shortread.withzip.min",
    "resources/pangenome.homo_sapiens.GRCh38.longread.withzip.min",
    "resources/pangenome.homo_sapiens.GRCh38.shortread.zipcodes",
    "resources/pangenome.homo_sapiens.GRCh38.longread.zipcodes",
]
missing = [f for f in want if f not in rule["inputs_expanded"]]
if missing:
    sys.exit(f"autoindex gate JSON: inputs_expanded missing {missing}")
PY
else
    for f in \
        resources/pangenome.homo_sapiens.GRCh38.dist \
        resources/pangenome.homo_sapiens.GRCh38.shortread.withzip.min \
        resources/pangenome.homo_sapiens.GRCh38.longread.withzip.min \
        resources/pangenome.homo_sapiens.GRCh38.shortread.zipcodes \
        resources/pangenome.homo_sapiens.GRCh38.longread.zipcodes; do
        grep -qF "     input ✓: $f" /tmp/oxo-dryrun-autoindex-gate-$$.txt \
            || { echo "autoindex gate: $f not reported as satisfied input"; exit 1; }
    done
fi
autoindex_cleanup
trap - EXIT
echo "  default lists the rule; gated plan omits it and map_reads_vg sees the five staged inputs"

echo "==> as_artifact branch: fdr_as_artifact = \"present\" splices the flag"
# Upstream calling/fdr-control/events/some_id/as_artifact (v6.13.0): when the
# optional list is set, every control-fdr call receives --as-artifact.
sed -e 's/^fdr_as_artifact = ""$/fdr_as_artifact = "present"/' \
    main.oxoflow > .as-artifact-test-tmp.oxoflow
grep -q '^fdr_as_artifact = "present"$' .as-artifact-test-tmp.oxoflow
trap 'rm -f .as-artifact-test-tmp.oxoflow' EXIT
"$OXO" debug .as-artifact-test-tmp.oxoflow > /tmp/oxo-debug-as-artifact-$$.txt 2>&1
[ "$(grep -cF 'as_artifact="--as-artifact present"' /tmp/oxo-debug-as-artifact-$$.txt)" -eq 9 ] \
    || { echo "as_artifact branch: --as-artifact present not spliced into the FDR rules"; exit 1; }
rm -f .as-artifact-test-tmp.oxoflow
trap - EXIT
echo "  all 9 control-fdr templates (8 default-path + gated fusions) pass --as-artifact present"

echo "==> UMI branch: dry-run with umi_read set"
# Exclusive-gate sanity: setting umi_read must activate the annotate_umis flow
# (bam_index_sorted -> umi_tools group -> mark_duplicates with --BARCODE_TAG BX)
# instead of the plain dedup; the BQSR chain keeps the DNA path.
sed -e 's/^umi_read = ""$/umi_read = "fq1"/' \
    main.oxoflow > .umi-test-tmp.oxoflow
grep -q '^umi_read = "fq1"$' .umi-test-tmp.oxoflow
trap 'rm -f .umi-test-tmp.oxoflow' EXIT
"$OXO" dry-run .umi-test-tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-umi-$$.txt 2>&1
# Plan lines instantiate wildcards, so match rule-name prefixes and require
# [run state for the positive checks. The two-space anchor before "[run"
# keeps `mark_duplicates` from matching its `mark_duplicates_umi` twin.
grep -qE "^  [0-9]+\. mapping::bam_index_sorted[^ ]*  \[run" /tmp/oxo-dryrun-umi-$$.txt \
    || { echo "UMI branch: bam_index_sorted not scheduled"; exit 1; }
grep -qE "^  [0-9]+\. mapping::annotate_umis[^ ]*  \[run" /tmp/oxo-dryrun-umi-$$.txt \
    || { echo "UMI branch: annotate_umis not scheduled"; exit 1; }
grep -qE "^  [0-9]+\. mapping::mark_duplicates_umi[^ ]*  \[run" /tmp/oxo-dryrun-umi-$$.txt \
    || { echo "UMI branch: mark_duplicates_umi not scheduled"; exit 1; }
if grep -qE "^  [0-9]+\. mapping::mark_duplicates  \[run" /tmp/oxo-dryrun-umi-$$.txt; then
    echo "UMI branch: plain mark_duplicates unexpectedly scheduled"; exit 1
fi
grep -qE "^  [0-9]+\. mapping::recalibrate_base_qualities[^ ]*  \[run" /tmp/oxo-dryrun-umi-$$.txt \
    || { echo "UMI branch: DNA recalibrate_base_qualities not scheduled"; exit 1; }
if grep -qE "^  [0-9]+\. mapping::recalibrate_base_qualities_rna[^ ]*  \[run" /tmp/oxo-dryrun-umi-$$.txt; then
    echo "UMI branch: rna recalibrate_base_qualities unexpectedly scheduled"; exit 1
fi
rm -f .umi-test-tmp.oxoflow
trap - EXIT
echo "  annotate_umis -> mark_duplicates_umi on; plain mark_duplicates off; DNA BQSR kept"

echo "==> RNA branch: dry-run with datatype=rna"
# get_recalibrate_quality_input RNA branch: SplitNCigarReads is inserted and
# the BQSR chain re-sources from results/split/{sample}.bam; the DNA twins
# and the consensus twins must stay off.
sed -e 's/^datatype = "dna"$/datatype = "rna"/' \
    main.oxoflow > .rna-test-tmp.oxoflow
grep -q '^datatype = "rna"$' .rna-test-tmp.oxoflow
trap 'rm -f .rna-test-tmp.oxoflow' EXIT
"$OXO" dry-run .rna-test-tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-rna-$$.txt 2>&1
grep -qE "^  [0-9]+\. fusion::star_index[^ ]*  \[run" /tmp/oxo-dryrun-rna-$$.txt \
    || { echo "RNA branch: fusion::star_index not scheduled"; exit 1; }
grep -qE "^  [0-9]+\. fusion::star_align[^ ]*  \[run" /tmp/oxo-dryrun-rna-$$.txt \
    || { echo "RNA branch: fusion::star_align not scheduled"; exit 1; }
grep -qE "^  [0-9]+\. mapping::sort_alignments_star[^ ]*  \[run" /tmp/oxo-dryrun-rna-$$.txt \
    || { echo "RNA branch: sort_alignments_star not scheduled"; exit 1; }
grep -qE "^  [0-9]+\. mapping::mark_duplicates_star[^ ]*  \[run" /tmp/oxo-dryrun-rna-$$.txt \
    || { echo "RNA branch: mark_duplicates_star not scheduled"; exit 1; }
if grep -qE "^  [0-9]+\. mapping::map_reads_vg[^ ]*  \[run" /tmp/oxo-dryrun-rna-$$.txt; then
    echo "RNA branch: vg giraffe map_reads_vg unexpectedly scheduled"; exit 1
fi
if grep -qE "^  [0-9]+\. mapping::mark_duplicates  \[run" /tmp/oxo-dryrun-rna-$$.txt; then
    echo "RNA branch: DNA mark_duplicates unexpectedly scheduled"; exit 1
fi
grep -qE "^  [0-9]+\. mapping::splitncigarreads[^ ]*  \[run" /tmp/oxo-dryrun-rna-$$.txt \
    || { echo "RNA branch: splitncigarreads not scheduled"; exit 1; }
grep -qE "^  [0-9]+\. mapping::bam_index_split[^ ]*  \[run" /tmp/oxo-dryrun-rna-$$.txt \
    || { echo "RNA branch: bam_index_split not scheduled"; exit 1; }
grep -qE "^  [0-9]+\. mapping::recalibrate_base_qualities_rna[^ ]*  \[run" /tmp/oxo-dryrun-rna-$$.txt \
    || { echo "RNA branch: recalibrate_base_qualities_rna not scheduled"; exit 1; }
grep -qE "^  [0-9]+\. mapping::apply_bqsr_rna[^ ]*  \[run" /tmp/oxo-dryrun-rna-$$.txt \
    || { echo "RNA branch: apply_bqsr_rna not scheduled"; exit 1; }
if grep -qE "^  [0-9]+\. mapping::recalibrate_base_qualities  \[run" /tmp/oxo-dryrun-rna-$$.txt; then
    echo "RNA branch: DNA recalibrate_base_qualities unexpectedly scheduled"; exit 1
fi
if grep -qE "^  [0-9]+\. mapping::apply_bqsr  \[run" /tmp/oxo-dryrun-rna-$$.txt; then
    echo "RNA branch: DNA apply_bqsr unexpectedly scheduled"; exit 1
fi
if grep -qE "^  [0-9]+\. consensus::(recalibrate_base_qualities|apply_bqsr)_consensus[^ ]*  \[run" /tmp/oxo-dryrun-rna-$$.txt; then
    echo "RNA branch: consensus BQSR twins unexpectedly scheduled"; exit 1
fi
rm -f .rna-test-tmp.oxoflow
trap - EXIT
echo "  STAR alignment/sort/dedup -> splitncigarreads -> *_rna BQSR on; vg giraffe, DNA and consensus twins off"

echo "==> testcase branch: dry-run with testcase_activate + testcase_locus"
# Debug module: both ported callers must schedule their
# gather_observations/testcase pair; nothing consumes results/testcases/
# (opt-in like upstream).
sed -e 's/^testcase_activate = false$/testcase_activate = true/' \
    -e 's/^testcase_locus = ""$/testcase_locus = "chr1:1000-2000"/' \
    main.oxoflow > .testcase-test-tmp.oxoflow
grep -q '^testcase_activate = true$' .testcase-test-tmp.oxoflow
grep -q '^testcase_locus = "chr1:1000-2000"$' .testcase-test-tmp.oxoflow
trap 'rm -f .testcase-test-tmp.oxoflow' EXIT
"$OXO" dry-run .testcase-test-tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-testcase-$$.txt 2>&1
grep -qE "^  [0-9]+\. testcase::gather_observations_[^ ]*  \[run" /tmp/oxo-dryrun-testcase-$$.txt \
    || { echo "testcase branch: gather_observations rules not scheduled"; exit 1; }
grep -qE "^  [0-9]+\. testcase::testcase_[^ ]*  \[run" /tmp/oxo-dryrun-testcase-$$.txt \
    || { echo "testcase branch: testcase rules not scheduled"; exit 1; }
[ "$(grep -cE "^  [0-9]+\. testcase::(gather_observations|testcase)_[^ ]*  \[run" /tmp/oxo-dryrun-testcase-$$.txt)" -eq 4 ] \
    || { echo "testcase branch: expected 4 testcase rules scheduled"; exit 1; }
rm -f .testcase-test-tmp.oxoflow
trap - EXIT
echo "  gather_observations_* + testcase_* scheduled for both callers"

echo "==> fusions branch: dry-run with calling=fusions + fusion_activate"
# Fusions-continuation gate: the calling module re-wires to consume arriba
# candidates (convert_fusions_to_vcf) and the arriba preprocess/call twins
# join the plan; the fusion:: STAR/arriba family activates.
sed -e 's/^calling = "variants"$/calling = "fusions"/' \
    -e 's/^fusion_activate = false$/fusion_activate = true/' \
    main.oxoflow > .fusions-test-tmp.oxoflow
grep -q '^calling = "fusions"$' .fusions-test-tmp.oxoflow
grep -q '^fusion_activate = true$' .fusions-test-tmp.oxoflow
trap 'rm -f .fusions-test-tmp.oxoflow' EXIT
"$OXO" dry-run .fusions-test-tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-fusions-$$.txt 2>&1
grep -qE "^  [0-9]+\. fusion::arriba[^ ]*  \[run" /tmp/oxo-dryrun-fusions-$$.txt \
    || { echo "fusions branch: fusion::arriba not scheduled"; exit 1; }
grep -qE "^  [0-9]+\. fusion::convert_fusions[^ ]*  \[run" /tmp/oxo-dryrun-fusions-$$.txt \
    || { echo "fusions branch: fusion::convert_fusions not scheduled"; exit 1; }
grep -qE "^  [0-9]+\. calling::varlociraptor_preprocess_arriba[^ ]*  \[run" /tmp/oxo-dryrun-fusions-$$.txt \
    || { echo "fusions branch: varlociraptor_preprocess_arriba not scheduled"; exit 1; }
grep -qE "^  [0-9]+\. calling::varlociraptor_call_arriba[^ ]*  \[run" /tmp/oxo-dryrun-fusions-$$.txt \
    || { echo "fusions branch: varlociraptor_call_arriba not scheduled"; exit 1; }
grep -qE "^  [0-9]+\. filtering::merge_calls_fusions[^ ]*  \[run" /tmp/oxo-dryrun-fusions-$$.txt \
    || { echo "fusions branch: merge_calls_fusions not scheduled"; exit 1; }
grep -qE "^  [0-9]+\. table::vembrane_table_fusions[^ ]*  \[run" /tmp/oxo-dryrun-fusions-$$.txt \
    || { echo "fusions branch: vembrane_table_fusions not scheduled"; exit 1; }
grep -qE "^  [0-9]+\. report::process_fusion_call_tables[^ ]*  \[run" /tmp/oxo-dryrun-fusions-$$.txt \
    || { echo "fusions branch: process_fusion_call_tables not scheduled"; exit 1; }
grep -qE "^  [0-9]+\. report::datavzrd_fusion_calls[^ ]*  \[run" /tmp/oxo-dryrun-fusions-$$.txt \
    || { echo "fusions branch: datavzrd_fusion_calls not scheduled"; exit 1; }
if grep -qE "^  [0-9]+\. fusion::star_index[^ ]*  \[skip" /tmp/oxo-dryrun-fusions-$$.txt; then
    echo "fusions branch: fusion::star_index unexpectedly skipped"; exit 1
fi
rm -f .fusions-test-tmp.oxoflow
trap - EXIT
echo "  fusion:: family + arriba preprocess/call twins + fusions table/report exports on"

echo "==> fusions exports: default plan must keep the fusions exports gated off"
# The three fusions-export rules gate on config.calling; the default plan
# (calling = "variants") must not schedule any of them.
for rule in "table::vembrane_table_fusions" "report::process_fusion_call_tables" "report::datavzrd_fusion_calls"; do
    if grep -qE "^  [0-9]+\. ${rule}[^ ]*  \[run" /tmp/oxo-dryrun-$$.txt; then
        echo "default plan: ${rule} unexpectedly scheduled"; exit 1
    fi
done
echo "  vembrane_table_fusions / process_fusion_call_tables / datavzrd_fusion_calls off in the default plan"

echo "==> sample swaps (v6.12.0 optional): off in the default plan"
# Upstream gates the somalier plot pair on sample_swaps/activate (default
# false); with the gate off the whole five-rule chain must stay out of the
# default plan.
for rule in "qc::somalier_find_sites" "qc::somalier_extract" "qc::somalier_groups" "qc::somalier_relate" "qc::plot_putative_sample_swaps"; do
    if grep -qE "^  [0-9]+\. ${rule}[^ ]*  \[run" /tmp/oxo-dryrun-$$.txt; then
        echo "default plan: ${rule} unexpectedly scheduled"; exit 1
    fi
done
echo "  somalier find_sites / extract / groups / relate / plot off in the default plan"

echo "==> sample swaps branch: dry-run with sample_swaps_activate = true"
sed -e 's/^sample_swaps_activate = false$/sample_swaps_activate = true/' \
    main.oxoflow > .swaps-test-tmp.oxoflow
grep -q '^sample_swaps_activate = true$' .swaps-test-tmp.oxoflow
trap 'rm -f .swaps-test-tmp.oxoflow' EXIT
"$OXO" dry-run .swaps-test-tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-swaps-$$.txt 2>&1
for rule in "qc::somalier_find_sites" "qc::somalier_extract" "qc::somalier_groups" "qc::somalier_relate" "qc::plot_putative_sample_swaps"; do
    grep -qE "^  [0-9]+\. ${rule}[^ ]*  \[run" /tmp/oxo-dryrun-swaps-$$.txt \
        || { echo "sample swaps branch: ${rule} not scheduled"; exit 1; }
done
rm -f .swaps-test-tmp.oxoflow
trap - EXIT
echo "  somalier find_sites / extract / groups / relate / plot on when activated"

echo "==> atomize branch: dry-run with calling_atomize = true"
# Upstream calling/atomize: the bcftools norm --atomize + sort chain and the
# atomized scatter input schedule, the atomized preprocess twin (with
# --atomic-candidate-variants) replaces the plain one (exclusive when gates).
sed -e 's/^calling_atomize = false$/calling_atomize = true/' \
    main.oxoflow > .atomize-test-tmp.oxoflow
grep -q '^calling_atomize = true$' .atomize-test-tmp.oxoflow
trap 'rm -f .atomize-test-tmp.oxoflow' EXIT
"$OXO" dry-run .atomize-test-tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-atomize-$$.txt 2>&1
for rule in "candidate_calling::freebayes_atomize" "candidate_calling::freebayes_atomize_sort" "candidate_calling::scatter_candidates_freebayes_atomized" "calling::varlociraptor_preprocess_freebayes_atomized"; do
    grep -qE "^  [0-9]+\. ${rule}[^ ]*  \[run" /tmp/oxo-dryrun-atomize-$$.txt \
        || { echo "atomize branch: ${rule} not scheduled"; exit 1; }
done
# Exclusive-gate sanity: the plain preprocess twin (no atomize flag) must be
# off; the two-space anchor keeps this from matching the _atomized twin.
if grep -qE "^  [0-9]+\. calling::varlociraptor_preprocess_freebayes  \[run" /tmp/oxo-dryrun-atomize-$$.txt; then
    echo "atomize branch: plain varlociraptor_preprocess_freebayes unexpectedly scheduled"; exit 1
fi
rm -f .atomize-test-tmp.oxoflow
trap - EXIT
echo "  atomize chain + atomized scatter/preprocess twins on; plain preprocess twin off"

echo "==> primer fixtures and engine-rendered shells"
[ -s test/fixtures/primers_fa1.fa ] || { echo "primer fixture primers_fa1.fa missing/empty"; exit 1; }
[ -s test/fixtures/primers_fa2.fa ] || { echo "primer fixture primers_fa2.fa missing/empty"; exit 1; }

echo "==> target reachability: every gated branch joins a no-t plan"
# trim branch
sed -e 's/^trimming_activate = false$/trimming_activate = true/' main.oxoflow > .trim-audit-tmp.oxoflow
trap 'rm -f .trim-audit-tmp.oxoflow' EXIT
"$OXO" dry-run .trim-audit-tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-trim-$$.txt 2>&1
for rule in trimming::get_sra trimming::fastp_pipe trimming::fastp_se trimming::fastp_pe mapping::merge_trimmed_fastqs_r1_trimmed mapping::merge_trimmed_fastqs_r2_trimmed; do
    grep -qE "^  [0-9]+\. ${rule}([^ ]*)?  \[run" /tmp/oxo-dryrun-trim-$$.txt \
        || { echo "trimming branch: ${rule} not scheduled"; exit 1; }
done
if grep -qE "^  [0-9]+\. mapping::merge_trimmed_fastqs_r1  \[run" /tmp/oxo-dryrun-trim-$$.txt; then
    echo "trimming branch: raw passthrough merge unexpectedly scheduled"; exit 1
fi
rm -f .trim-audit-tmp.oxoflow
trap - EXIT
echo "  trimming leaves + trimmed merge scheduled"

# primer single-end branch
sed -e 's/^primers_activate = false$/primers_activate = true/' \
    -e 's|^primers_fa1 = ""$|primers_fa1 = "test/fixtures/primers_fa1.fa"|' \
    main.oxoflow > .primers-audit-tmp.oxoflow
trap 'rm -f .primers-audit-tmp.oxoflow' EXIT
"$OXO" dry-run .primers-audit-tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-primers-$$.txt 2>&1
if grep -q 'workflow-level inputs missing' /tmp/oxo-dryrun-primers-$$.txt; then
    echo "primer single branch: workflow-level inputs missing"; exit 1
fi
if grep -q 'input ✗: test/fixtures/primers_fa' /tmp/oxo-dryrun-primers-$$.txt; then
    echo "primer single branch: primer fixture not found as input"; exit 1
fi
"$OXO" debug .primers-audit-tmp.oxoflow > /tmp/oxo-debug-primers-single-$$.txt 2>&1
for rule in mapping_bwa::bwa_index primers::map_primers primers::filter_unmapped_primers primers::primer_to_bed primers::build_primer_regions primers::assign_primers primers::filter_primerless_reads primers::trim_primers primers::bam_index_trimmed mapping::recalibrate_base_qualities_primers mapping::apply_bqsr_primers; do
    grep -qE "^  [0-9]+\. ${rule}([^ ]*)?  \[run" /tmp/oxo-dryrun-primers-$$.txt \
        || { echo "primer single branch: ${rule} not scheduled"; exit 1; }
done
if grep -qE "^  [0-9]+\. primers::map_primers_paired" /tmp/oxo-dryrun-primers-$$.txt; then
    echo "primer single branch: paired rule unexpectedly scheduled"; exit 1
fi
if grep -qE "^  [0-9]+\. mapping::apply_bqsr  \[run" /tmp/oxo-dryrun-primers-$$.txt; then
    echo "primer single branch: plain apply_bqsr unexpectedly scheduled"; exit 1
fi
rm -f .primers-audit-tmp.oxoflow
trap - EXIT
echo "  single-end primer chain + trimmed BQSR twins scheduled; paired/plain twins off"

# primer paired-end branch
sed -e 's/^primers_activate = false$/primers_activate = true/' \
    -e 's|^primers_fa1 = ""$|primers_fa1 = "test/fixtures/primers_fa1.fa"|' \
    -e 's|^primers_fa2 = ""$|primers_fa2 = "test/fixtures/primers_fa2.fa"|' \
    main.oxoflow > .primers-paired-audit-tmp.oxoflow
trap 'rm -f .primers-paired-audit-tmp.oxoflow' EXIT
"$OXO" dry-run .primers-paired-audit-tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-primers-paired-$$.txt 2>&1
if grep -q 'workflow-level inputs missing' /tmp/oxo-dryrun-primers-paired-$$.txt; then
    echo "primer paired branch: workflow-level inputs missing"; exit 1
fi
if grep -q 'input ✗: test/fixtures/primers_fa' /tmp/oxo-dryrun-primers-paired-$$.txt; then
    echo "primer paired branch: primer fixture not found as input"; exit 1
fi
"$OXO" debug .primers-paired-audit-tmp.oxoflow > /tmp/oxo-debug-primers-paired-$$.txt 2>&1
for rule in primers::map_primers_paired primers::filter_unmapped_primers_paired primers::primer_to_bed_paired primers::build_primer_regions_paired primers::trim_primers; do
    grep -qE "^  [0-9]+\. ${rule}([^ ]*)?  \[run" /tmp/oxo-dryrun-primers-paired-$$.txt \
        || { echo "primer paired branch: ${rule} not scheduled"; exit 1; }
done
if grep -qE "^  [0-9]+\. primers::map_primers  \[run" /tmp/oxo-dryrun-primers-paired-$$.txt; then
    echo "primer paired branch: single map_primers unexpectedly scheduled"; exit 1
fi
grep -qF '-bedpe' /tmp/oxo-dryrun-primers-paired-$$.txt \
    || { echo "primer paired branch: bedpe conversion missing"; exit 1; }
rm -f .primers-paired-audit-tmp.oxoflow
trap - EXIT
echo "  paired primer chain (bedpe/-F 12/paired bwa) scheduled"
python3 -I test/check_rendered_shells.py \
  --default-debug /tmp/oxo-debug-$$.txt \
  --primers-single-debug /tmp/oxo-debug-primers-single-$$.txt \
  --primers-paired-debug /tmp/oxo-debug-primers-paired-$$.txt

# MAF gating: variants, fusions and combined mode
sed -e 's/^maf_activate = false$/maf_activate = true/' main.oxoflow > .maf-audit-tmp.oxoflow
trap 'rm -f .maf-audit-tmp.oxoflow' EXIT
"$OXO" dry-run .maf-audit-tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-maf-$$.txt 2>&1
for rule in maf::group_bcf_to_vcf_variants maf::group_vcf_to_maf_variants; do
    grep -qE "^  [0-9]+\. ${rule}([^ ]*)?  \[run" /tmp/oxo-dryrun-maf-$$.txt \
        || { echo "MAF variants branch: ${rule} not scheduled"; exit 1; }
done
if grep -qE "^  [0-9]+\. maf::group_vcf_to_maf_fusions" /tmp/oxo-dryrun-maf-$$.txt; then
    echo "MAF variants branch: fusions MAF unexpectedly scheduled"; exit 1
fi
grep -qF 'Gene,MAX_AF,' /tmp/oxo-dryrun-maf-$$.txt \
    || { echo "MAF branch: MAX_AF retain-ann missing"; exit 1; }
if grep -qF 'gnomADg_AF' /tmp/oxo-dryrun-maf-$$.txt; then
    echo "MAF branch: stale gnomADg_AF field present"; exit 1
fi
rm -f .maf-audit-tmp.oxoflow
trap - EXIT
sed -e 's/^calling = "variants"$/calling = "fusions"/' \
    -e 's/^fusion_activate = false$/fusion_activate = true/' \
    -e 's/^maf_activate = false$/maf_activate = true/' \
    main.oxoflow > .maf-fus-audit-tmp.oxoflow
trap 'rm -f .maf-fus-audit-tmp.oxoflow' EXIT
"$OXO" dry-run .maf-fus-audit-tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-maf-fus-$$.txt 2>&1
for rule in maf::group_bcf_to_vcf_fusions maf::group_vcf_to_maf_fusions; do
    grep -qE "^  [0-9]+\. ${rule}([^ ]*)?  \[run" /tmp/oxo-dryrun-maf-fus-$$.txt \
        || { echo "MAF fusions branch: ${rule} not scheduled"; exit 1; }
done
if grep -qE "^  [0-9]+\. maf::group_vcf_to_maf_variants" /tmp/oxo-dryrun-maf-fus-$$.txt; then
    echo "MAF fusions-only branch: variants MAF unexpectedly scheduled"; exit 1
fi
rm -f .maf-fus-audit-tmp.oxoflow
trap - EXIT
echo "  MAF variants/fusions gated on config.calling; MAX_AF retained"

# population / plugins / benchmarking / bwa / burden / signatures
for spec in \
  "population_db_activate:population::clean_population_db population::gather_annotated_calls population::population_filter_variants population::population_db_update report::process_call_tables_population" \
  "plugins_activate:plugins::download_cadd_scores_for_vep" \
  "benchmarking_activate:benchmarking::chm_eval_sample benchmarking::chm_namesort benchmarking::chm_to_fastq benchmarking::chm_eval_kit benchmarking::chromosome_map" \
  "bwa_align_activate:mapping_bwa::bwa_index mapping_bwa::map_reads_bwa mapping::sort_alignments_bwa mapping::mark_duplicates_bwa" \
  "mutational_burden_activate:burden_signatures::determine_coding_regions burden_signatures::calculate_covered_coding_sites burden_signatures::estimate_mutational_burden_curve burden_signatures::estimate_mutational_burden_hist" \
  "mutational_signatures_activate:burden_signatures::download_cosmic_signatures burden_signatures::create_mutational_context_file burden_signatures::annotate_mutational_signatures burden_signatures::join_mutational_signatures burden_signatures::plot_mutational_signatures"; do
    key="${spec%%:*}"
    rules="${spec#*:}"
    sed -e "s/^${key} = false\$/${key} = true/" main.oxoflow > .branch-audit-tmp.oxoflow
    "$OXO" dry-run .branch-audit-tmp.oxoflow --samples first:1 > "/tmp/oxo-dryrun-${key}-$$.txt" 2>&1
    for rule in $rules; do
        grep -qE "^  [0-9]+\. ${rule}([^ ]*)?  \[run" "/tmp/oxo-dryrun-${key}-$$.txt" \
            || { echo "${key}: ${rule} not scheduled"; exit 1; }
    done
    rm -f .branch-audit-tmp.oxoflow
done
if grep -qE "^  [0-9]+\. benchmarking::(gather_benchmark_calls|chm_eval|rename_chromosomes)  \[run" /tmp/oxo-dryrun-benchmarking_activate-$$.txt; then
    echo "benchmarking branch: unported chm sample orphan rules unexpectedly targeted"; exit 1
fi
# Population annotation branch: the default process_call_tables twin is off,
# the population twin consumes the cleaned DB + index and passes
# --population-db. The default plan keeps the plain twin.
if grep -qE "^  [0-9]+\. report::process_call_tables  \[run" /tmp/oxo-dryrun-population_db_activate-$$.txt; then
    echo "population branch: default process_call_tables unexpectedly scheduled"; exit 1
fi
if grep -qE "^  [0-9]+\. report::process_call_tables_population  \[run" /tmp/oxo-dryrun-$$.txt; then
    echo "default plan: process_call_tables_population unexpectedly scheduled"; exit 1
fi
grep -qE "^  [0-9]+\. report::process_call_tables  \[run" /tmp/oxo-dryrun-$$.txt \
    || { echo "default plan: process_call_tables not scheduled"; exit 1; }
sed -e 's/^population_db_activate = false$/population_db_activate = true/' main.oxoflow > .pop-branch-debug-tmp.oxoflow
trap 'rm -f .pop-branch-debug-tmp.oxoflow' EXIT
"$OXO" debug .pop-branch-debug-tmp.oxoflow > /tmp/oxo-debug-population-$$.txt 2>&1
grep -qF -- '--population-db results/population_db.cleaned.bcf' /tmp/oxo-debug-population-$$.txt \
    || { echo "population branch: --population-db cleaned DB flag missing"; exit 1; }
rm -f .pop-branch-debug-tmp.oxoflow
trap - EXIT
grep -qF 'GRCh38.111.fasta.amb' /tmp/oxo-dryrun-bwa_align_activate-$$.txt \
    || { echo "bwa branch: .fasta index outputs missing from plan"; exit 1; }
if grep -qE "^  [0-9]+\. mapping::(map_reads_vg|sort_alignments|mark_duplicates)  \[run" /tmp/oxo-dryrun-bwa_align_activate-$$.txt; then
    echo "bwa branch: vg giraffe mapping/dedup unexpectedly scheduled"; exit 1
fi
echo "  population, plugins, benchmarking leaves, bwa, burden and signatures reachable when activated"

# consensus branch
sed -e 's/^consensus_activate = false$/consensus_activate = true/' main.oxoflow > .consensus-audit-tmp.oxoflow
trap 'rm -f .consensus-audit-tmp.oxoflow' EXIT
"$OXO" dry-run .consensus-audit-tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-consensus-$$.txt 2>&1
for rule in mapping_bwa::bwa_index consensus::calc_consensus_reads consensus::map_consensus_reads_pe consensus::map_consensus_reads_se consensus::merge_consensus_reads consensus::sort_consensus_reads consensus::bam_index_consensus consensus::recalibrate_base_qualities_consensus consensus::apply_bqsr_consensus; do
    grep -qE "^  [0-9]+\. ${rule}([^ ]*)?  \[run" /tmp/oxo-dryrun-consensus-$$.txt \
        || { echo "consensus branch: ${rule} not scheduled"; exit 1; }
done
if grep -qE "^  [0-9]+\. mapping::recalibrate_base_qualities  \[run" /tmp/oxo-dryrun-consensus-$$.txt; then
    echo "consensus branch: default recalibrate_base_qualities unexpectedly scheduled"; exit 1
fi
grep -qF 'bwa index -p resources/genome.dna.homo_sapiens.GRCh38.111.fasta ' /tmp/oxo-dryrun-consensus-$$.txt \
    || { echo "consensus branch: bwa index prefix missing .fasta"; exit 1; }
rm -f .consensus-audit-tmp.oxoflow
trap - EXIT
echo "  consensus re-mapping + BQSR chain scheduled via consensus_activate with .fasta bwa index"

# target_regions list branch
printf 'chr1\t0\t100\n' > .target-regions-audit-tmp1.bed
printf 'chr2\t50\t150\n' > .target-regions-audit-tmp2.bed
python3 - <<'PY'
from pathlib import Path
t = Path('main.oxoflow').read_text()
old = 'target_regions = ""'
new = 'target_regions = [".target-regions-audit-tmp1.bed", ".target-regions-audit-tmp2.bed"]'
assert old in t
Path('.tr-audit-tmp.oxoflow').write_text(t.replace(old, new, 1))
PY
trap 'rm -f .target-regions-audit-tmp1.bed .target-regions-audit-tmp2.bed .tr-audit-tmp.oxoflow' EXIT
"$OXO" dry-run .tr-audit-tmp.oxoflow --samples first:1 > /tmp/oxo-dryrun-tr-$$.txt 2>&1
for rule in regions::get_target_regions regions::filter_group_regions_expanded_targets candidate_calling::filter_offtarget_variants_freebayes candidate_calling::filter_offtarget_variants_delly candidate_calling::scatter_candidates_freebayes_targets candidate_calling::scatter_candidates_delly_targets; do
    grep -qE "^  [0-9]+\. ${rule}([^ ]*)?  \[run" /tmp/oxo-dryrun-tr-$$.txt \
        || { echo "target_regions list branch: ${rule} not scheduled"; exit 1; }
done
if grep -qE "^  [0-9]+\. (regions::filter_group_regions_expanded|candidate_calling::scatter_candidates_freebayes|candidate_calling::scatter_candidates_delly)  \[run" /tmp/oxo-dryrun-tr-$$.txt; then
    echo "target_regions list branch: no-target twin unexpectedly scheduled"; exit 1
fi
"$OXO" debug .tr-audit-tmp.oxoflow > /tmp/oxo-debug-tr-$$.txt 2>&1
grep -qF '.target-regions-audit-tmp1.bed .target-regions-audit-tmp2.bed' /tmp/oxo-debug-tr-$$.txt \
    || { echo "target_regions list branch: merged cat inputs not expanded"; exit 1; }
grep -qF 'bedtools intersect -a /dev/stdin -b resources/target_regions/target_regions.bed' /tmp/oxo-debug-tr-$$.txt \
    || { echo "target_regions list branch: region intersect command missing"; exit 1; }
rm -f .target-regions-audit-tmp1.bed .target-regions-audit-tmp2.bed .tr-audit-tmp.oxoflow
trap - EXIT
echo "  target_regions list merges both BEDs; target twins filter regions/candidates; no-target twins off"

echo "==> default plan stays at 89 rules after branch target additions"
grep -qE 'Summary: 89 rules' /tmp/oxo-dryrun-$$.txt \
    || { echo "default plan count changed from 89 rules"; exit 1; }
echo "  default plan 89 rules"

echo "==> clean-tree dry-run reproducibility (engine 0.35/0.38 JSON plan)"
# No rule may be reported as skipped for missing optional inputs on a clean
# tree: every scheduled rule's inputs are planned outputs or existing
# resources. The four former optional="any" rules must be runnable.
# Engine 0.35's JSON plan omits the top-level `runnable`/`optional_skipped`
# keys (0.38 adds them); assert those keys when present and independently
# require empty missing_inputs, no optional-skip reasons and 89/89 `run`.
"$OXO" dry-run main.oxoflow --samples first:1 --json > /tmp/oxo-dryrun-json-$$.json 2>/dev/null
python3 - /tmp/oxo-dryrun-json-$$.json <<'PY'
import json, sys
plan = json.load(open(sys.argv[1]))
if "runnable" in plan:
    if not plan["runnable"]:
        sys.exit("clean-tree plan: not runnable")
elif plan.get("blocked"):
    sys.exit(f"clean-tree plan: blocked {plan['blocked']}")
if plan.get("missing_inputs"):
    sys.exit(f"clean-tree plan: missing_inputs {plan['missing_inputs']}")
if plan.get("optional_skipped"):
    sys.exit(f"clean-tree plan: optional_skipped {plan['optional_skipped']}")
bad = [(p["name"], p.get("reason")) for p in plan["plan"] if p["status"] != "run"]
if bad:
    sys.exit(f"clean-tree plan: non-run rules {bad}")
opt_reasons = [
    p["name"] for p in plan["plan"]
    if "optional" in str(p.get("reason", "")).lower()
]
if opt_reasons:
    sys.exit(f"clean-tree plan: optional-input skip reasons {opt_reasons}")
must_run = {
    "regions::filter_group_regions_expanded",
    "candidate_calling::scatter_candidates_freebayes",
    "candidate_calling::scatter_candidates_delly",
}
names = {p["name"] for p in plan["plan"]}
missing = sorted(must_run - names)
if missing:
    sys.exit(f"clean-tree plan: formerly optional rules not scheduled {missing}")
if len(plan["plan"]) != 89:
    sys.exit(f"clean-tree plan: expected 89 rules, got {len(plan['plan'])}")
PY
echo "  clean-tree plan: 89/89 run, no optional/missing skips, runnable"

echo "==> static contracts and executed tests"
python3 -I test/check_gated_hardening.py
python3 -I test/test_gated_hardening_contracts.py
python3 -I test/check_audit_contracts.py
python3 -I test/test_audit_contracts.py
python3 -I test/test_audit_fixes.py
python3 -I test/test_population_annotation.py

echo "==> gated/secondary rendered-shell hardening (executed with stubs)"
python3 -I test/test_gated_shells.py

echo "==> sample/group parameterization"
OXO="$OXO" python3 -I test/test_sample_parameterization.py

echo "==> somalier --samples-from-env branches (executed with lightweight stubs)"
python3 -I test/test_somalier_env_modes.py

echo "==> engine scenario invalidation and fail-closed metadata"
OXO="$OXO" python3 -I test/test_engine_guards.py

echo "==> documented minimum-engine metadata/scenario startup probe"
OXO="$OXO" python3 -I test/test_min_engine.py

echo "==> docs/config drift guards"
# Sample metadata keys drive every path: documented in README/config, with a
# copy-paste "Run on your own data" example.
for key in reads_dir sample_id group_name sample_alias sample_platform \
           sample_purity scenario_file calling datatype umi_read; do
    grep -qE "^${key} = " main.oxoflow \
        || { echo "config key ${key} missing from main.oxoflow"; exit 1; }
    grep -qF "\`${key}\`" README.md \
        || { echo "README does not document ${key}"; exit 1; }
done
for arg in '--arg sample_id=' '--arg group_name=' '--arg reads_dir=' \
           '--arg sample_alias=' '--arg sample_purity='; do
    grep -qF -- "$arg" README.md \
        || { echo "README does not document sample arg ${arg}"; exit 1; }
done
grep -qF '### Run on your own data' README.md \
    || { echo "README: run-on-your-own-data section missing"; exit 1; }
# Offline/pre-staged keys and arguments documented in README/config.
for key in skip_ref_downloads skip_pangenome_autoindex delly_excluded_regions datavzrd_spells_dir; do
    grep -qE "^${key} = " main.oxoflow \
        || { echo "config key ${key} missing from main.oxoflow"; exit 1; }
    grep -qF "\`${key}\`" README.md \
        || { echo "README does not document ${key}"; exit 1; }
done
for arg in '--arg skip_ref_downloads=true' '--arg delly_excluded_regions=' \
           '--arg skip_pangenome_autoindex=true' '--arg datavzrd_spells_dir='; do
    grep -qF -- "$arg" README.md \
        || { echo "README does not document offline arg ${arg}"; exit 1; }
done
grep -qF 'same tool versions and equivalent analysis steps, invoked through oxo-flow' README.md \
    || { echo "README: accurate oxo-flow wording missing"; exit 1; }
# Metadata rating must not contradict the README verification claim.
rating=$(sed -n 's/^  "rating": "\([^"]*\)".*/\1/p' metadata.json)
[ -n "$rating" ] || { echo "metadata.json: rating field missing"; exit 1; }
grep -qF 'Verification scope' README.md \
    || { echo "README: verification scope statement missing"; exit 1; }
if [ "$rating" = "live-verified" ] && ! grep -qF 'live-tested' README.md; then
    echo "metadata.json rating ${rating} contradicts README (no live-tested claim)"; exit 1
fi
# VEP binary/cache pairing and the metadata compute cap stay aligned.
grep -qF 'ensembl-vep=115.2' README.md \
    || { echo "README: VEP 115.2 / release-111 cache note missing"; exit 1; }
grep -qF 'release **111**' README.md \
    || { echo "README: VEP cache release 111 note missing"; exit 1; }
grep -qF 'up to 24 threads / 32 GB per rule' README.md \
    || { echo "README: compute cap no longer 24 threads / 32 GB"; exit 1; }
grep -qF 'up to 24 threads / 32 GB per rule' metadata.json \
    || { echo "metadata.json: compute requirement disagrees with README"; exit 1; }
if grep -qF '64 CPUs' metadata.json; then
    echo "metadata.json: stale 64-CPU compute requirement"; exit 1
fi
echo "  README/metadata agree: sample metadata + own-data recipe, offline keys, public-doc sanitization, verification scope, VEP pairing, 24-thread cap"

echo "==> rerun-idempotency guards"
python3 -I test/check_rerun_guards.py
python3 -I test/test_rerun_guards.py
# Rendered default commands must carry the overwrite/fail-closed flags too
# (source-module checks above already cover every rule, including gated ones).
[ "$(grep -cF -- '--force_overwrite' /tmp/oxo-debug-$$.txt)" -eq 3 ] \
    || { echo "rendered VEP commands: --force_overwrite count is not 3"; exit 1; }
[ "$(grep -cF 'set -euo pipefail' /tmp/oxo-debug-$$.txt)" -ge 20 ] \
    || { echo "rendered commands: fail-closed shell count unexpectedly low"; exit 1; }
grep -qF 'multiqc --force ' /tmp/oxo-debug-$$.txt \
    || { echo "rendered multiqc command missing --force"; exit 1; }
grep -qF 'bcftools index -f ' /tmp/oxo-debug-$$.txt \
    || { echo "rendered bcftools index command missing -f"; exit 1; }
echo "  VEP overwrite+pipefail, bcftools index -f, multiqc --force, datavzrd overwrite-output"

echo "==> candidate filter semantics (vembrane when available)"
# Executes the configured expression on the upstream HIGH/MODERATE/LOW fixture.
# CI installs vembrane (and fails on skips); a local host without vembrane skips.
python3 -I test/check_candidate_filter.py

echo "PASS"
