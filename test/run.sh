#!/usr/bin/env bash
# Acceptance test for the oxo-flow-varlociraptor port.
# Usage: ./test/run.sh            (uses ./main.oxoflow)
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}

echo "==> validate"
"$OXO" validate main.oxoflow

echo "==> lint (warnings are acceptable, errors are not)"
"$OXO" lint main.oxoflow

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
# optional --as-artifact switch; the default plan must carry neither.
[ "$(grep -cF -- "--events somatic_tumor_high somatic_tumor_medium --fdr 0.05" /tmp/oxo-debug-$$.txt)" -eq 8 ] \
    || { echo "default FDR events are not somatic_tumor_high somatic_tumor_medium"; exit 1; }
if grep -qE -- "--events [^ ]*present" /tmp/oxo-debug-$$.txt; then
    echo "default FDR events still include present"; exit 1
fi
if grep -qE 'as_artifact="--as-artifact [^" ]+' /tmp/oxo-debug-$$.txt; then
    echo "default FDR controls unexpectedly pass --as-artifact"; exit 1
fi
echo "  candidate filter keeps MODERATE+HIGH; FDR events high+medium, no present"

echo "==> delly excluded-regions override: empty keeps curl, local path copies"
# Default: the upstream runtime download command is unchanged.
grep -qF 'curl https://raw.githubusercontent.com/dellytools/delly/main/excludeTemplates/human.hg38.excl.tsv -o results/regions/human.hg38.delly_excluded.bed &> logs/download_delly_regions/human_hg38.log' /tmp/oxo-debug-$$.txt \
    || { echo "default delly rule: upstream curl command missing"; exit 1; }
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
echo "  empty = upstream curl; local path = cp to the same output"

echo "==> pangenome autoindex memory target: empty omits -M, value splices -M before positionals"
# Default: the expanded autoindex shell keeps the upstream vg invocation and
# only builds the -M flag when the config value is non-empty.
grep -qF 'autoindex_mem=""' /tmp/oxo-debug-$$.txt \
    || { echo "default autoindex rule: empty autoindex_mem not found"; exit 1; }
grep -qF 'if [ -n "" ]; then' /tmp/oxo-debug-$$.txt \
    || { echo "default autoindex rule: empty memory guard not found"; exit 1; }
grep -qF 'vg autoindex --workflow sr-giraffe --workflow lr-giraffe --threads 64' /tmp/oxo-debug-$$.txt \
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
# Default: the active report rules receive the empty value, so
# scripts/datavzrd.py leaves the rendered YAML untouched (online spells).
[ "$(grep -cF -- '--spells-dir ""' /tmp/oxo-debug-$$.txt)" -eq 2 ] \
    || { echo "default datavzrd rules: --spells-dir empty not passed"; exit 1; }
# Override: a staged spells directory is threaded into the datavzrd rules.
sed -e 's|^datavzrd_spells_dir = ""$|datavzrd_spells_dir = "/staged/datavzrd_spells"|' \
    main.oxoflow > .spells-test-tmp.oxoflow
grep -q '^datavzrd_spells_dir = "/staged/datavzrd_spells"$' .spells-test-tmp.oxoflow
trap 'rm -f .spells-test-tmp.oxoflow' EXIT
"$OXO" debug .spells-test-tmp.oxoflow > /tmp/oxo-debug-spells-$$.txt 2>&1
[ "$(grep -cF -- '--spells-dir "/staged/datavzrd_spells"' /tmp/oxo-debug-spells-$$.txt)" -eq 2 ] \
    || { echo "datavzrd spells dir override: --spells-dir not expanded in active report rules"; exit 1; }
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
for f in \
    resources/pangenome.homo_sapiens.GRCh38.dist \
    resources/pangenome.homo_sapiens.GRCh38.shortread.withzip.min \
    resources/pangenome.homo_sapiens.GRCh38.longread.withzip.min \
    resources/pangenome.homo_sapiens.GRCh38.shortread.zipcodes \
    resources/pangenome.homo_sapiens.GRCh38.longread.zipcodes; do
    grep -qF "     input ✓: $f" /tmp/oxo-dryrun-autoindex-gate-$$.txt \
        || { echo "autoindex gate: $f not reported as satisfied input"; exit 1; }
done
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
[ "$(grep -cF 'as_artifact="--as-artifact present"' /tmp/oxo-debug-as-artifact-$$.txt)" -eq 8 ] \
    || { echo "as_artifact branch: --as-artifact present not spliced into the FDR rules"; exit 1; }
rm -f .as-artifact-test-tmp.oxoflow
trap - EXIT
echo "  8 control-fdr rules pass --as-artifact present"

echo "==> UMI branch: dry-run with umi_read set"
# Exclusive-gate sanity: setting umi_read must activate the annotate_umis flow
# (bam_index_sorted -> umi_tools group -> mark_duplicates with --BARCODE_TAG BX)
# instead of the plain dedup; the BQSR chain keeps the DNA path.
sed -e 's/^umi_read = ""$/umi_read = "some-umi"/' \
    main.oxoflow > .umi-test-tmp.oxoflow
grep -q '^umi_read = "some-umi"$' .umi-test-tmp.oxoflow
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
echo "  splitncigarreads -> *_rna BQSR on; DNA and consensus twins off"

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
# The three fusions-export rules gate on the group's `calling` metadata; the
# default plan (calling = "variants") must not schedule any of them.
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

echo "==> docs/config drift guards"
# Frozen single-sample contract: README must state the supported sample id and
# group and the rename sweep (arbitrary [[sample_groups]] ids do not work).
grep -qF 'The current port freezes the sample id `SRR702070` and' README.md \
    || { echo "README: frozen single-sample contract missing"; exit 1; }
grep -qF 'group name `SRR702070_group`' README.md \
    || { echo "README: frozen sample group missing"; exit 1; }
grep -qF 'An arbitrary' README.md \
    || { echo "README: rename-sweep warning missing"; exit 1; }
# Offline bench profile keys and arguments documented in README/config.
for key in skip_ref_downloads skip_pangenome_autoindex delly_excluded_regions datavzrd_spells_dir; do
    grep -qE "^${key} = " main.oxoflow \
        || { echo "config key ${key} missing from main.oxoflow"; exit 1; }
    grep -qF "\`${key}\`" README.md \
        || { echo "README does not document ${key}"; exit 1; }
done
for arg in '--arg skip_ref_downloads=true' '--arg delly_excluded_regions=' \
           '--arg skip_pangenome_autoindex=true' '--arg datavzrd_spells_dir='; do
    grep -qF -- "$arg" README.md \
        || { echo "README does not document profile arg ${arg}"; exit 1; }
done
grep -qF '32-thread / 300 GB' README.md \
    || { echo "README: pre-built pangenome index job boundary missing"; exit 1; }
# Metadata rating must not contradict the README live claim.
rating=$(sed -n 's/^  "rating": "\([^"]*\)".*/\1/p' metadata.json)
[ -n "$rating" ] || { echo "metadata.json: rating field missing"; exit 1; }
if grep -qF 'The last live bench run predates this refresh' README.md; then
    echo "README live claim contradicts metadata rating ${rating}"; exit 1
fi
if [ "$rating" = "live-verified" ]; then
    grep -qF '942a6dcdc01344dab45da1543a61bdc9612b5980' README.md \
        || { echo "README live claim: verified commit missing"; exit 1; }
    grep -qF 'oxo-flow 0.35.1' README.md \
        || { echo "README live claim: live engine 0.35.1 missing"; exit 1; }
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
echo "  README/metadata agree: frozen sample id, offline profile keys, live claim, VEP pairing, 24-thread cap"

echo "==> rerun-idempotency guards"
python3 -I test/check_rerun_guards.py
python3 -I test/test_rerun_guards.py
# Rendered default commands must carry the overwrite/fail-closed flags too
# (source-module checks above already cover every rule, including gated ones).
[ "$(grep -cF -- '--force_overwrite' /tmp/oxo-debug-$$.txt)" -eq 3 ] \
    || { echo "rendered VEP commands: --force_overwrite count is not 3"; exit 1; }
[ "$(grep -cF 'set -euo pipefail' /tmp/oxo-debug-$$.txt)" -eq 3 ] \
    || { echo "rendered VEP commands: fail-closed shell count is not 3"; exit 1; }
grep -qF 'multiqc --force ' /tmp/oxo-debug-$$.txt \
    || { echo "rendered multiqc command missing --force"; exit 1; }
grep -qF 'bcftools index -f ' /tmp/oxo-debug-$$.txt \
    || { echo "rendered bcftools index command missing -f"; exit 1; }
echo "  VEP overwrite+pipefail, bcftools index -f, multiqc --force, datavzrd overwrite-output"

echo "==> candidate filter semantics (vembrane when available)"
# Executes the configured expression on the upstream HIGH/MODERATE/LOW fixture;
# the script reports a skip when vembrane is not installed (CI runner).
python3 -I test/check_candidate_filter.py

echo "PASS"
