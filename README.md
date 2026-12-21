# oxo-flow-varlociraptor — Small and structural variant calling with Varlociraptor

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-varlociraptor-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-varlociraptor-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-varlociraptor-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/oxo-flow-community/oxo-flow-varlociraptor/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-varlociraptor/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)

> ⇄ Official port of [`snakemake-workflows/dna-seq-varlociraptor`](https://github.com/snakemake-workflows/dna-seq-varlociraptor) @ `v6.13.1` — same tools, same commands; the port follows upstream's v6.13.1 pins (Varlociraptor 8.13.1, somalier 0.3.7, vembrane 2.6). Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

Align paired-end short reads against the 1000 Genomes human pangenome with vg
giraffe, call candidate small and structural variants with freebayes and
delly, and get a scenario-driven somatic call set from Varlociraptor: alignment
properties are estimated, variants are called under a tumor scenario, FDR is
controlled per variant type (SNV/INS/DEL/MNV/BND/INV/DUP/REP), and the calls
are annotated with VEP and dbSNFP, filtered, and rendered as an interactive
datavzrd report with an oncoprint-style label-sorting table. You get
pangenome-aligned, deduplicated and recalibrated BAMs, per-gene coverage
tables, FDR-controlled and annotated variant calls (BCF/VCF), the
postprocessed variant table, and the variant and gene-coverage HTML reports.

## Installation

### 1. Install oxo-flow

Requires **oxo-flow >= 0.12.0**. Release binary (recommended):

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/latest/download/oxo-flow-latest-x86_64-unknown-linux-gnu.tar.gz
tar xzf oxo-flow.tar.gz
sudo mv oxo-flow /usr/local/bin/
```

Alternatively via conda: `conda install -c bioconda oxo-flow-cli` (note: the
conda package may lag behind releases; other platform binaries are available
on the [releases page](https://github.com/Traitome/oxo-flow/releases)).

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-varlociraptor.git
cd oxo-flow-varlociraptor
```

### 3. Requirements

- **Input reads (user-provided)** — paired-end FASTQ at
  `reads_dir/SRR702070_1.fastq.gz` and `reads_dir/SRR702070_2.fastq.gz`
  (paired-end only). **The current port freezes the sample id `SRR702070` and
  group name `SRR702070_group` in the rule paths and shell commands** (the
  upstream single-row `config/samples.tsv`); `[[sample_groups]]` declares that
  one group and `[sample_groups.metadata] calling` selects `variants` or
  `fusions`. The remaining sample metadata (alias `tumor`, platform
  `ILLUMINA`, purity 1.0, datatype `dna`) is frozen in
  `resources/scenarios/SRR702070_group.yaml` and
  `resources/datavzrd/*.variables.json`, not read from config. To run on your
  own data either overwrite the two fixture-named FASTQs under `reads_dir`
  (keep the file names), or rename the sample/group by sweeping the literal
  names (replace `SRR702070_group` before `SRR702070`) across `main.oxoflow`,
  `modules/*.oxoflow`, `resources/scenarios/` (rename the scenario file),
  `resources/datavzrd/*.variables.json` and `test/generate_fixture.py`, and
  update the alias in the scenario/variables files if desired. An arbitrary
  sample id does **not** work without that sweep. The repository ships tiny
  synthetic FASTQ fixtures (`test/fixtures/raw/`), so the default config
  validates and dry-runs cleanly without any downloads.
- **Reference data (none to prepare, or provide your own)** — by default all
  reference resources are downloaded by the workflow itself into `resources/`,
  exactly like upstream: the GRCh38 primary assembly FASTA (Ensembl release
  111) plus `.fai`/`.dict` indices, the Ensembl release 111 GTF annotation,
  the VEP cache and plugins (release 111), REVEL scores, the Ensembl
  known-variants VCFs, and the HPRC v1.1 human pangenome graph (tens of GB
  total — see Disk; requires unimpeded network access to ensembl.org,
  zenodo.org and the AWS human-pangenomics bucket). To use pre-downloaded
  databases instead, place them at the paths the `ref::` rules declare (see
  `modules/ref.oxoflow` `output =` lines) and run with
  `skip_ref_downloads=true`. If the pangenome
  index outputs produced by `ref::pangenome_autoindex` are already built
  elsewhere (e.g. on a large-memory job) and staged at those paths, also set
  `skip_pangenome_autoindex=true` to gate off the `vg autoindex` rule itself;
  the five files are then consumed as `resources/` inputs by
  `mapping::map_reads_vg`.
- **Compute** — up to 24 threads / 32 GB per rule declared on the default path
  (freebayes candidate calling: 24 threads, with a 24-way freebayes-parallel
  split and `bcftools view --threads 23`; vg giraffe mapping: 24 threads and
  `samtools view --threads 23`; pangenome autoindex: 24 threads; samtools
  sort: 16 threads / 32G; Varlociraptor calling: 8G; consensus/bam-name
  sorting: 16 threads / 64G when the gated branches are on). Shell thread
  counts match the declared resources, keeping each job inside the runner's
  `--max-threads` cap; the engine's pre-flight resource budget refuses runs
  whose declared threads exceed that cap.
- **Tools** — conda environments with pinned versions, one env per tool pin
  set under `envs/` (declared per rule via `[rules.environment]` in the
  module files). No containers are used; conda/mamba is required at runtime.
  `envs/vep.yaml` pins `ensembl-vep=115.2` (the `v8.0.0/bio/vep/{annotate,cache}`
  wrapper environment at upstream v6.13.1) while the annotation and cache rules
  target the Ensembl release **111** cache/plugins (upstream
  `ref.release: 111`). That binary/cache pairing is upstream-faithful, not a
  port deviation; the live bench run completed `annotation::annotate_variants`
  with the release-111 cache and VEP 115.2 (empty annotate log), and the
  networked download rules fetch release 111 for the same env.
- **Reproducibility caveat** — the delly excluded-regions BED
  (`results/regions/human.hg38.delly_excluded.bed`,
  `regions::download_delly_excluded_regions`) is fetched at runtime from
  delly's `main` branch
  (`raw.githubusercontent.com/dellytools/delly/main/excludeTemplates/human.hg38.excl.tsv`,
  with a `ghfast.top` mirror fallback), so its content can change upstream
  without a pinned version. Re-run reproducibility of the delly candidate
  step therefore depends on that upstream file; on hosts without outbound
  network access, set `delly_excluded_regions` to a staged local copy.
- **Disk** — the reference downloads under `resources/` are large (pangenome
  graph ~4.2 GB, known-variants VCF ~12 GB, VEP cache ~26 GB, genome ~3 GB and
  annotation ~1.4 GB unpacked; ≈44 GB compressed downloads / ≈50 GB unpacked
  total, plus ≈46 GB for the five pangenome Giraffe index outputs when
  pre-built), and `results/` grows with BAMs, BCFs, tables and reports.

### Offline / air-gapped deployment (bench profile)

The catalog live bench computes on an air-gapped node (no outbound egress) in
Slurm launch mode and passes an operator profile
(`etc/profiles/oxo-flow-varlociraptor.args`) with:

```
--arg skip_ref_downloads=true
--arg delly_excluded_regions=<BENCH_HOME>/refdata/varlociraptor/human.hg38.excl.tsv
--arg skip_pangenome_autoindex=true
--arg datavzrd_spells_dir=<BENCH_HOME>/refdata/varlociraptor/datavzrd_spells
```

References are staged once under `<BENCH_HOME>/refdata/varlociraptor/` (genome
FASTA/`.fai`, annotation GTF, REVEL zip, known-variants VCF, pangenome `.gbz`,
VEP cache/plugins, delly excluded-regions TSV, the datavzrd spells tree and
the five pangenome Giraffe index files) and symlinked into the checkout's
declared `resources/` paths. The five `ref::pangenome_autoindex` outputs were
built once in a dedicated 32-thread / 300 GB Slurm job (vg 1.73.0, ~46 min)
because `vg autoindex`'s longread-minimizer phase was OOM-killed inside the
default per-job memory limit; with `skip_pangenome_autoindex=true` that rule is
gated off and `mapping::map_reads_vg` consumes the staged index files as
`resources/` inputs. `delly_excluded_regions` replaces the runtime GitHub
download of delly's excluded-regions TSV, and `datavzrd_spells_dir` supplies
the four staged spell directories (`v1.2.2/med/clin-sig`,
`v1.2.2/logic/boolean`, `v1.5.0/med/alleles`, `v1.6.0/stats/p-value`) so the
datavzrd report resolves spells without network access. On a networked host
the default config (`skip_ref_downloads=false`,
`skip_pangenome_autoindex=false`, empty overrides) downloads everything itself
and is unchanged.

## Usage

```bash
# Point OXO at your oxo-flow binary (>= 0.12.0)
export OXO=oxo-flow

# 1. Validate and lint the workflow
"$OXO" validate main.oxoflow
"$OXO" lint main.oxoflow

# 2. Preview the execution plan (the shipped fixtures are the default config)
"$OXO" dry-run main.oxoflow --samples first:1

# 3. Run with your own data: put SRR702070_1/2.fastq.gz under reads_dir
#    (or rename the frozen sample/group — see Requirements), then
"$OXO" run main.oxoflow -j 1

# Acceptance test (validate + lint + dry-run + debug):
bash test/run.sh
```

The port covers the **default-parameter execution path** for a single tumor
sample group (`SRR702070_group`, sample `SRR702070`, alias `tumor`, purity
1.0, calling mode `variants`): pangenome mapping, candidate calling,
Varlociraptor calling + FDR control over 8 variant types, VEP/dbSNFP
annotation, filtering, and the datavzrd report. The upstream branch modules
(trimming, primers, MAF export, population-db filtering, plugins, CHM1
benchmarking, bwa alignment, consensus-read calling, mutational
burden/signatures, fusion calling, testcase debug rendering) are ported as
gated modules, off by default — see "Gated branch modules"; DGIdb annotation
of the final calls lives in `annotation.oxoflow`, also gated. Two
sample-level branches of the default-path mapping module are gated on config
keys instead of separate modules: `umi_read` (UMI-annotated dedup via
umi_tools + picard `--BARCODE_TAG BX`) and `datatype = "rna"`, which routes
alignment to splice-aware STAR (`fusion::star_index`/`star_align`, then
`mapping::sort_alignments_star`/`mark_duplicates_star`) instead of vg giraffe,
then GATK SplitNCigarReads and split-BAM-sourced BQSR. Gated branch terminal
outputs are marked `target = true`, so activating a branch key joins that
branch to a default no-`-t` plan.
`oxo-flow validate` counts every rule unconditionally: 214 rules / 472
dependencies (88 rules execute on the default path alone; the executor skips
the 126 gated/alternative rules at run time when their key is `false`).

### Configuration

| config key | upstream | default | notes |
|---|---|---|---|
| `reads_dir` | `config/units.tsv` | `test/fixtures/raw` | input FASTQs; upstream uses absolute /projects/... paths, the port reads from the repo fixtures |
| `skip_ref_downloads` | — | `false` | `true` when reference databases are pre-placed at the `ref::` resource paths |
| `skip_pangenome_autoindex` | — | `false` | `true` to gate off `ref::pangenome_autoindex` when its five declared index outputs (`resources/pangenome.homo_sapiens.GRCh38.{dist,shortread.withzip.min,longread.withzip.min,shortread.zipcodes,longread.zipcodes}`) are pre-built and staged at those paths (typically with `skip_ref_downloads=true`); `mapping::map_reads_vg` consumes them as existing `resources/` inputs; default `false` leaves the plan identical to today |
| `delly_excluded_regions` | — | `""` | optional local copy of delly's excluded-regions TSV for `regions::download_delly_excluded_regions`; empty (default) keeps the runtime GitHub download, a local path copies that file to `results/regions/human.hg38.delly_excluded.bed` with no network access (not gated by `skip_ref_downloads`) |
| `pangenome_autoindex_mem` | — | `""` | optional target-memory cap (`-M <value>`, e.g. `"60G"`) for `vg autoindex` in `ref::pangenome_autoindex`; empty (default) leaves the upstream vg autoindex command unchanged with no `-M` flag, non-empty splices `-M <value>` before the positional output/input arguments (vg otherwise plans for half of host RAM and can OOM inside a cgroup/Slurm memory limit) |
| `datavzrd_spells_dir` | — | `""` | optional local datavzrd spells tree (`<version>/<category>/<spell>/spell.yaml`, e.g. staged under `BENCH_HOME/refdata/` for an air-gapped host); when non-empty `scripts/datavzrd.py` rewrites every rendered spell url (`vX.Y.Z/<category>/<spell>`) to the matching local `spell.yaml` before invoking datavzrd, with no network access; empty (default) keeps the online `datavzrd/datavzrd-spells` fetch unchanged |
| `trimming_activate` | `trimming` section | `false` | SRA download (fasterq-dump) + fastp trimming rules; fastp_pe trimmed mates feed `mapping::merge_trimmed_fastqs_*_trimmed` and the rest of the mapping pipeline |
| `primers_activate` / `primers_fa1` / `primers_fa2` | `primers/trimming` | `false` / `""` / `""` | fgbio primer assignment/trimming flow; `primers_fa2` empty selects the single-end branch (bed, `-F 4`, `--first-of-pair`); non-empty selects the paired branch (bedpe, `-F 12`, paired bwa mapping); set `primers_fa1` (and `primers_fa2` for paired panels) when activating. The trimmed BAM feeds the primer-aware BQSR twins `mapping::recalibrate_base_qualities_primers`/`apply_bqsr_primers` |
| `maf_activate` | `maf/activate` | `false` | vcf2maf.pl MAF export; both variants and fusions terminal rules are targets and are gated on the group's `calling` metadata; `--retain-ann` uses `MAX_AF` |
| `population_db_activate` / `population_db_path` / `population_db_alias` / `population_db_fdr` / `population_db_events` | `population/db/*` | `false` / `resources/population_db.variants.bcf` / `tumor` / `0.05` / `somatic_tumor_high,somatic_tumor_medium` | population-db FDR control + db update (events comma-joined) |
| `bwa_align_activate` | linear-reference branch of `mapping.smk` | `false` | `map_reads_bwa` + `bwa_index` + `sort_alignments_bwa`/`mark_duplicates_bwa` (and UMI twins) feed `results/dedup`; vg giraffe mapping is gated off for DNA when this is on, and RNA still takes priority via STAR |
| `mutational_burden_activate` / `mutational_burden_events` | `mutational_burden/*` | `false` / `somatic_tumor_low,somatic_tumor_medium,somatic_tumor_high` | covered-coding-sites count + burden curve/hist (events comma-joined) |
| `mutational_signatures_activate` | `mutational_signatures` section | `false` | COSMIC v3.4 signature fitting + plots |
| `sample_swaps_activate` | `sample_swaps/activate` (v6.12.0) | `false` | somalier putative sample-swap chain (`qc::somalier_*` + the swap graph/heatmap plots); opt-in like upstream, which still reports a somalier-related failure (fix pending upstream) |
| `benchmarking_activate` | `benchmarking.smk` | `false` | CHM1/CHM13 benchmark flow. Executable leaves (`chm_eval_sample` chain, `chm_eval_kit`, `chromosome_map`) are targets; the chm sample group vertical slice (chm reads through mapping/calling/filtering) is not ported, so `gather_benchmark_calls`, `rename_chromosomes` and `chm_eval` keep orphan inputs and are intentionally not targets |
| `plugins_activate` / `cadd_build` / `cadd_version` / `cadd_variant_type` | `plugins.smk` / `wildcards` | `false` / `GRCh38` / `v1.7` / `snv` | CADD score download for VEP; `snv` fetches `whole_genome_SNVs.tsv.gz`, `indels` fetches `gnomad.genomes.r4.0.indel.tsv.gz`, other values fail closed |
| `fusion_activate` | `fusion_calling.smk` (star_arriba meta wrapper) | `false` | STAR + Arriba fusion candidate calling; with a group whose `calling` metadata includes `fusions`, the candidates continue into the varlociraptor calling flow (`calling::*_arriba`, gated on the metadata) and through the fusions FDR-control chain (`filtering::*_fusions`, BND-only, same gate), then out through the fusions vembrane table (`table::vembrane_table_fusions`), the arriba-joined table (`report::process_fusion_call_tables`) and the datavzrd fusion-call report (`report::datavzrd_fusion_calls`) |
| `target_regions` | `target_regions` list (regions.smk) | `""` | one BED path or a list of BED paths (all merged + chr-stripped by `regions::get_target_regions` via `cat {input}` over the expanded list), intersected into the per-group regions, and the fixed candidates offtarget-filtered pre-scatter; empty string or empty list = whole-genome calling as today |
| `consensus_activate` | `calc_consensus_reads/activate` | `false` | fragment-consensus read collapse + re-mapping to the bwa reference (8 rules); combine with `bwa_align_activate`, `markduplicates_extra = "--TAG_DUPLICATE_SET_MEMBERS true"` and `freebayes_min_alternate_count = 1` |
| `dgidb_activate` / `annotation_selection` | `annotations/dgidb` / `get_final_selected_annotation` | `false` / `db_annotated` | DGIdb annotation of the final calls; set `annotation_selection = "dgidb_annotated"` together with `dgidb_activate` |
| `freebayes_min_alternate_count` | `params/freebayes` | `2` | upstream: `1` when consensus reads are on |
| `candidate_filter` | `calling/candidates` | `ANN['IMPACT'] in ['MODERATE', 'HIGH']` | vembrane expression selecting candidates for Varlociraptor; since v6.12.0 (upstream #490) the default keeps HIGH as well as MODERATE impact variants |
| `freebayes_use_best_n_alleles` | `params/freebayes/use_best_n_alleles` | `""` | upstream (v6.11.0) optional allele cap `--use-best-n-alleles N`; empty = upstream unset = freebayes all-alleles default |
| `fdr_events` / `fdr_as_artifact` | `calling/fdr-control/events/some_id/{varlociraptor,as_artifact}` | `somatic_tumor_high somatic_tumor_medium` / `""` | space-separated varlociraptor events for FDR control; v6.13.0 dropped `present` from the default list and added the optional `--as-artifact` flag (setting `fdr_as_artifact = "present"` splices it into all nine `control_fdr` rules) |
| `calling_atomize` | `calling/atomize` | `false` | upstream (v6.11.1) freebayes atomization: `freebayes_atomize`/`freebayes_atomize_sort` (bcftools norm --atomize + sort), the atomized scatter input and `--atomic-candidate-variants` on the freebayes preprocess (exclusive when-gated twins) |
| `markduplicates_extra` | `params/picard/MarkDuplicates` + `get_markduplicates_extra` | `""` | extra MarkDuplicates args; upstream adds `--TAG_DUPLICATE_SET_MEMBERS true` when consensus reads are on |
| `umi_read` | `config/samples.tsv` `umi_read` column | `""` | UMI-containing reads: the sorted BAM is passed through `umi_tools group` (`mapping::annotate_umis`) and MarkDuplicates consumes the annotated BAM with `--BARCODE_TAG BX` (`mapping::mark_duplicates_umi`); empty (default) mirrors an empty upstream samples.tsv column = UMI flow off |
| `datatype` | `config/samples.tsv` `datatype` column (`get_aligner` + `get_recalibrate_quality_input`) | `"dna"` | `"rna"` routes alignment to STAR (`fusion::star_index`/`star_align`, `mapping::sort_alignments_star`, `mark_duplicates_star`) instead of vg giraffe, inserts GATK SplitNCigarReads (`mapping::splitncigarreads`) and re-sources the BQSR chain from `results/split/{sample}.bam` (`*_rna` twins); `"dna"` keeps the vg giraffe path. The remaining upstream datatype branches (long-read) are not ported |
| `testcase_activate` / `testcase_locus` / `varlociraptor_call_extra` | `testcase.smk` (debug module) | `false` / `""` / `""` | render a varlociraptor testcase directory (`varlociraptor call variants --testcase-prefix`, `results/testcases/...`) for both ported callers; opt-in like upstream (no rule-all consumer), `{locus}` = `testcase_locus` (e.g. `chr1:1000-2000`) |

Per-group calling mode: the upstream `config/samples.tsv` `calling` column (variants | fusions | variants,fusions) is ported as `[sample_groups.metadata] calling` (default row `variants`). The fusions continuation rules in `calling.oxoflow` are gated on it (`wildcard.calling == "fusions" || wildcard.calling == "variants,fusions"`), so groups without the row or with `variants` keep today's exact behavior.

The remaining upstream parameters of the ported path are pinned to the
upstream default values (see `config/scenario.yaml` and the module files):
event id `some_id` (variants + fusions types, events
somatic_tumor_high / somatic_tumor_medium, FDR threshold 0.05, mode
`local-smart`), VEP cache/plugins directories `resources/vep/{cache,plugins}`,
REVEL score file `resources/revel_scores.tsv.gz`, dbSNFP
`resources/variation.vcf.gz`, and the datavzrd report templates. The default
FDR event list no longer includes `present` (upstream v6.13.0), and no
`--as-artifact` flag is passed unless `fdr_as_artifact` is set.

### Gated branch modules

Eleven upstream branch modules are ported as separate files under `modules/`,
each gated by `when = "config.<key>_activate"` (default `false`, so the
default path is unchanged). Each module header documents its rule map,
frozen wildcards, deviations, and excluded upstream rules:

Three further upstream gates are ported inside the default-path modules
(`regions.oxoflow`, `candidate_calling.oxoflow`, `calling.oxoflow`,
`qc.oxoflow`): the config-level `target_regions` (restrict per-group regions
and offtarget-filter the fixed candidates pre-scatter), the per-group
`calling` metadata (fusions continuation), and `sample_swaps_activate` (the
somalier swap chain, off by default like upstream). All default to off /
`variants`, keeping the default plan unchanged.

| module | upstream rules | notes |
|---|---|---|
| `modules/trimming.oxoflow` | SRA download + fastp | `envs/sra_tools.yaml` + `envs/fastp.yaml`; leaves are targets and trimmed mates feed `mapping::merge_trimmed_fastqs_*_trimmed` |
| `modules/primers.oxoflow` | fgbio primer flow | primer panel frozen to `uniform`; needs `bwa_index` with `.fasta` index files; supports single (`primers_fa1`) and paired (`primers_fa1`+`primers_fa2`) branches; trimmed BAM feeds the primer-aware BQSR twins |
| `modules/maf.oxoflow` | vcf2maf.pl export | variants/fusions pairs gate on the group's `calling` metadata and are targets when `maf_activate` is on; fusions producer is the gated `filtering::merge_calls_fusions` |
| `modules/population.oxoflow` | population-db filter/update + `gather_annotated_calls` | db read as-is, no input edge (upstream `before_update` flag); annotated-callset selection via `config.annotation_selection`; feeds `report::process_call_tables_population` (cleaned DB + index → `population` report column) |
| `modules/plugins.oxoflow` | CADD download | REVEL rules already ported in `ref.oxoflow` |
| `modules/benchmarking.oxoflow` | CHM1 benchmark (8 rules) | executable download/eval-kit/chromosome-map leaves are targets; the chm sample group vertical slice (chm reads through calling/filtering) is not ported, so `gather_benchmark_calls`/`rename_chromosomes`/`chm_eval` remain orphan-input rules and are not targets |
| `modules/mapping_bwa.oxoflow` | bwa index + align | `envs/bwa.yaml`; `.fasta`-suffixed index outputs/inputs; feeds the bwa sort/dedup twins in `mapping.oxoflow` |
| `modules/burden_signatures.oxoflow` | mutational burden + signatures | 20 VAF thresholds (5..100 step 5); `gather_annotated_calls` feeds the burden input |
| `modules/consensus.oxoflow` | consensus-read calling flow (10 rules) | `calc_consensus_reads` (+ primer-trimmed input twin when primers are active) + re-mapping + BQSR on the consensus BAM; needs the `.fasta`-suffixed bwa index (its gate includes `consensus_activate`) |
| `modules/fusion.oxoflow` | star_arriba candidate calling | ends at the group candidate BCF; with the group's `calling` metadata including `fusions` the candidates continue into the varlociraptor calling flow (`calling::*_arriba`, gated); `envs/star.yaml` + `envs/arriba.yaml` |
| `modules/testcase.oxoflow` | `testcase.smk` debug module (`gather_observations` + `testcase`) | renders `results/testcases/{group}/{caller}/{locus}` via `varlociraptor call variants --testcase-prefix`; `{locus}` frozen to `config.testcase_locus`, directory + `.completed` marker output; opt-in like upstream (no rule-all consumer); `envs/bcftools.yaml` + `envs/varlociraptor.yaml` |

## Source

Upstream: **[snakemake-workflows/dna-seq-varlociraptor](https://github.com/snakemake-workflows/dna-seq-varlociraptor)** @ `v6.13.1` (commit `42164f27228d23c8abfbce0d64c784666e82e385`), MIT license. Created 2026-08-15, updated 2026-12-16; this workflow may lag behind upstream releases. See [NOTICE.md](NOTICE.md) for attribution.

The v6.13.1 refresh (this repository at commit
`942a6dcdc01344dab45da1543a61bdc9612b5980`) was verified with oxo-flow 0.35.1:
`validate` (189 rules / 371 dependencies), `lint`, `dry-run`, the
focused checks in `test/run.sh`, and a full live bench run on 2026-12-15 over
the shipped tiny fixtures with the offline staged references described above.
The G4 audit fixes in this branch change default-path outputs (annotation
filter, SWISSPROT table column, upstream default report sort) and shell
guards, so the historical live evidence below is scoped to that prior commit;
a fresh live bench run is required before claiming live-verified status for
this branch (the updated plan validates at 214 rules / 472 dependencies). Under the bench profile the default path completed
**80/80 scheduled rules with exit 0** (the 88 default-path rules minus the
reference-download and pangenome-autoindex rules gated off by the profile), and
the surface-bound evidence pair is published on the catalog's `evidence` branch
(`evidence/oxo-flow-varlociraptor/evidence/live/1-045f60c2554e74d78976e839c384f5ef3324ae1dcc6bf1c753957103818717ca.json`,
surface hash `sha256:045f60c2554e74d78976e839c384f5ef3324ae1dcc6bf1c753957103818717ca`,
engine 0.35.1, exit 0). CI runs the same `test/run.sh` on oxo-flow 0.35.0.
That live run exercises only the default-path configuration: no gated branch
module, `calling = "fusions"`, `target_regions`, `umi_read`,
`datatype = "rna"`, `consensus_activate`, `sample_swaps_activate`,
`calling_atomize` or non-default caller flag was active, so no live-parity
claim is made for branches not exercised. ganon taxonomic profiling and the
Snakemake `pipe()` trimming outputs are deferred (see Fidelity).

## Audit fixes (G4 scientific audit)

The following defects found in the independent scientific audit are fixed and
covered by executed tests, static contract checks and mutation self-checks in
`test/check_audit_contracts.py`, `test/test_audit_contracts.py`,
`test/test_audit_fixes.py` and `test/run.sh`:

- **Annotation filter**: `config/super_interesting_genes.tsv` now contains
  gene symbols (`MSH6`, `DDB2`) matching the configured
  `ANN['SYMBOL'] in AUX['super_interesting_genes']` expression; the upstream
  file's Ensembl IDs never matched and produced an empty filtered callset.
- **Branch reachability**: terminal outputs of the gated branch modules are
  `target = true`, so activating `trimming_activate`, `primers_activate`,
  `maf_activate`, `population_db_activate`, `plugins_activate`,
  `benchmarking_activate` (executable leaves), `bwa_align_activate`,
  `consensus_activate`, `mutational_burden_activate`,
  `mutational_signatures_activate`, `testcase_activate`, `sample_swaps_activate`
  or `calling = "fusions"` joins the branch to a no-`-t` plan; the consensus
  bwa index gate includes `consensus_activate`. The unported CHM sample slice
  remains an explicitly documented boundary (see `benchmarking_activate`).
- **RNA / bwa alignment routing**: `datatype = "rna"` routes to STAR
  (mirroring upstream `get_aligner`) instead of vg giraffe, through STAR
  sort/index/dedup twins; `bwa_align_activate` routes DNA alignment through
  `mapping::sort_alignments_bwa` and the bwa mark-duplicates/UMI twins into
  `results/dedup` (vg giraffe twins are gated off), matching upstream's
  `get_aligner` choice instead of running an orphan bwa side branch;
  `star_index` no longer forces `--genomeSAindexNbases 2`.
- **Primer contract**: bwa index files carry the upstream `.fasta` suffix for
  both producer and consumers; single/paired primer fastas select bed vs
  bedpe, `-F 4` vs `-F 12`, and `--first-of-pair` only for single-end; `-T/-k`
  short-primer flags are computed from sequence lengths; the trimmed BAM is
  wired into the primer-aware BQSR twins.
- **Fail-closed shells**: multi-command/pipeline rule shells run under
  `set -euo pipefail` with output validation; the MAF trailing `; ! (grep …)`
  status mask is replaced by strict mode plus explicit failure checks;
  `create_mutational_context.py` exits 1 on reference mismatches and writes
  outputs only after full validation.
- **Reference downloads**: all downloads use
  `scripts/download_helpers.sh download_retry` (curl `-fL -C -`, bounded
  attempts, nonzero exit when exhausted, non-empty check before move);
  `get_known_variants` concatenates explicit 1..22,X,Y,MT order (no lexical
  glob) and verifies every per-chromosome file; delly excluded regions uses
  `--fail` downloads or a validated local copy.
- **Table, MAF and report**: the default 35-column variant table includes
  `SWISSPROT` (`ANN['SWISSPROT']`) for the datavzrd AlphaMissense linkout;
  MAF uses `MAX_AF` instead of `gnomADg_AF` and gates variants/fusions on
  calling metadata; `process_call_tables` receives the upstream default sort
  `["binned max vaf", "impact", "revel"]`; datavzrd rules declare their
  `variables.json` inputs; CADD URLs honour `cadd_variant_type`.
- **Population DB report annotation (gated branch)**: `population_db_activate=true`
  restores the upstream population-frequency evidence: the cleaned population
  DB and its index are declared inputs of `report::process_call_tables_population`
  (which waits for `population::clean_population_db` /
  `population::bcf_index_cleaned_db`), `scripts/process-call-tables.py`
  restores the upstream `PopulationDb.annotate_row` logic behind
  `--population-db`, and the postprocessed parquet carries the `population`
  column (`sample:AF` pairs, comma-joined; NaN when no population record
  matches) consumed by the template's `population` column/popover.
  `test/test_population_annotation.py` executes the script on a minimal
  indexed population fixture and asserts the per-sample values (plus the
  no-flag, unmatched-position, zero-AF and rerun/failure negatives); the
  class materializes the upstream cached 1 kb fetch iterator because caching
  the one-shot pysam iterator loses annotations for later calls in the same
  window (found by the executed branch test). `test/run.sh` asserts the
  population branch plan wires the cleaned DB/index and `--population-db`.
- **Clean-tree reproducibility / conditional inputs**: no rule uses
  `optional = "any"` anymore. On a clean tree (engine 0.38.0), optional rules
  were reported `skip: optional inputs missing` in the dry-run plan even though
  their inputs were planned outputs, and only stale host outputs hid it. The
  upstream conditional `target_regions` inputs of `filter_group_regions_{expanded,covered}`
  and `scatter_candidates_{freebayes,delly}` (and the atomize scatter twin)
  are now exclusive `when`-gated twins on the same outputs: default twins take
  only guaranteed inputs/resources, `*_targets` twins declare the target BED or
  offtarget-filtered BCF (and therefore depend on their producers). The default
  plan is 88/88 `run`, `optional_skipped=[]`, `missing_inputs=[]`, `runnable=true`;
  the gated target/burden/atomize/population plans were checked to contain no
  skipped optional rules either. `test/run.sh` accepts both the engine 0.35 and
  0.38 JSON plan schemas: 0.35 omits the top-level `runnable`/`optional_skipped`
  keys, so the check asserts them when present and independently requires
  `missing_inputs=[]`, no optional-skip reasons and 88/88 `run`; CI's pinned
  v0.35.0 and the local 0.38.0 both pass.
- **Environment closure**: the audited env specs (`datavzrd`, `ensembl`,
  `filter_reads`, `chm_eval_sample`, `siglasso`) pin the complete exact
  linux-64 closure (`channel::name=version=build`); unused `jannovar` and
  `tabix` envs are removed.

## Fidelity

The port aims for byte-identical commands on the default path (apart from the
audit fixes above: gene symbols in the annotation aux file, SWISSPROT table
column, upstream default report sorting, aligned thread counts, and
fail-closed shell/overwrite guards). Known, deliberate deviations:

| upstream | port | reason |
|---|---|---|
| Snakemake removes/regenerates outputs on rerun; upstream wrappers pass no overwrite flags to VEP (`--stats_file`), `bcftools index`, `multiqc` or `datavzrd` | rerun-safe invocations: all three VEP annotate rules remove stale declared outputs, pass `--force_overwrite` and run under `set -euo pipefail`; every `bcftools index` passes `-f`; `multiqc` passes `--force`; `scripts/datavzrd.py` passes `--overwrite-output`; VEP plugin extraction creates existing dirs with `exist_ok=True` | oxo-flow `--rerun` re-executes rules without deleting declared outputs; without these guards VEP refuses an existing stats file, `bcftools index` refuses an existing `.csi`, MultiQC writes a suffixed `_N.html` instead of the declared report, and datavzrd refuses a non-empty output directory (observed in the 2026-12-15 rerun and host probes); clean first-run commands/results are unchanged apart from the explicit flags |
| `scatter.calling(16)` (rules run 16x, once per scatter item) | single chunk, `scatteritem=0` | the port freezes `scatteritem=0`; `rbt vcf-split` with one output chunk writes the whole callset, so the chunk content is identical to upstream's 16 chunks gathered with `bcftools concat -a` before `control_fdr` (oxo-flow does have a scatter construct; it is not exercised because the port's single sample makes the split work-identical) |
| rule outputs that are directories (VEP cache/plugins, oncoprint `label_sortings/`/`variant-oncoprints/` dirs) | directory + `.completed` marker file output | oxo-flow targets files, not directories |
| scenario rendered at run time from `config/scenario.yaml` (yte template) | pre-rendered `resources/scenarios/SRR702070_group.yaml` for the default sample group; the template is kept verbatim at `config/scenario.yaml` | one scenario (purity 1.0) in the default path |
| `download_vep_plugins.py` with a hard-coded Ensembl variation FTP list and fallback | the `--release`/`--output`/`--log` argv variant of the same wrapper port | one release (111), one output dir; the FTP fallback list was dropped as dead code in the default path |
| wrapper-utils based rules (calls, tables, report) | plain `python scripts/*.py` argv ports of the same wrappers | wrapper-utils is a Snakemake runtime; the ported scripts keep the wrapper logic verbatim |
| `filter_odds` | not ported | not reachable in the default path (mode local-smart selects the annotation-filtered `filtered_ann` callset via `get_control_fdr_input`); the population/burden branches consume `gather_annotated_calls` instead (ported in `population.oxoflow`) |
| template oncoprint views (`gene_oncoprint` / `variant_oncoprints` datasets) | empty (upstream defaults with a single group) | `prepare_oncoprint` itself runs and feeds the label-sorting table, exactly like upstream |
| vembrane filter expressions evaluated from Python at run time | precomputed literal expressions (`config.candidate_filter` for candidates, the 35-column table header/expression) | same semantics, evaluated once; the candidate expression is configurable with the upstream default |
| `calling/candidates: "'MODERATE' in ANN['IMPACT']"` (v6.11.4) | `config.candidate_filter = "ANN['IMPACT'] in ['MODERATE', 'HIGH']"` (upstream #490) spliced into both candidate filter rules | upstream v6.12.0 keeps HIGH impact variants as candidates; `test/run.sh` asserts both expanded commands and runs the expression on the upstream fixture when vembrane is available |
| `control-fdr --events present somatic_tumor_high somatic_tumor_medium` and no artifact flag (v6.11.4) | `--events {config.fdr_events}` (default `somatic_tumor_high somatic_tumor_medium`) plus optional `--as-artifact {config.fdr_as_artifact}` (default empty) | upstream v6.13.0 (varlociraptor 8.13) dropped `present` from the default events and added `as_artifact`; the port exposes both as config keys with upstream defaults, and the fusions BND rule uses the same flags |
| DECIPHER linkout on `row.gene`, no ProtVar, oncoprint parquet `position` inferred as float | upstream v6.12.0 linkout fixes adopted: DECIPHER on `row.symbol`, hidden `symbol` add-column, ProtVar linkout (missense/stop-gained, GRCh37/38 SNVs), `position` cast to `Int64` in `scripts/oncoprint.py` | without the Int64 cast the group-annotation concat turns positions into floats (e.g. 7675088.0) and breaks the genomic linkouts |
| upstream `config/units.tsv` absolute `/projects/...` read paths | `config.reads_dir` + sample group fixture paths | portability |
| Snakemake `temp()` outputs | `temporary = true` | engine equivalent |
| per-rule conda environments | one env per tool pin set (`envs/`) | same packages, same pins, consolidated |
| snakemake `before_update`/`update` flags (population db) | no input edge; the db path is read/written as-is | oxo-flow has no such flags; a declared input would create a DAG cycle (`validate` rejects it) |
| snakemake `temp()` outputs of the gated branch modules | plain outputs (`temporary = true` where the default path used it) | see the module headers; `join_mutational_signatures` writes with `>` instead of the upstream `>>` because the engine does not pre-delete outputs |
| snakemake script API (`snakemake.input/output/params`) in the 8 branch scripts | argv ports (`--output`/`--log` flags, comma-joined lists) | same logic verbatim, cf. the default-path script ports |
| chm sample group vertical slice (benchmarking) | not ported | the executable download/eval-kit/chromosome-map leaves are targets, but the chm sample is not in the port's `config/samples.tsv`, so the chm reads do not flow through mapping -> calling -> `control_fdr`; `gather_benchmark_calls`/`rename_chromosomes`/`chm_eval` keep orphan inputs and are intentionally not targets (documented boundary, not a verified path) |
| consensus-read calling (`calc_consensus_reads` flow) | `consensus.oxoflow`, gated on `consensus_activate` | upstream switches the `recalibrate_base_qualities`/`apply_bqsr` input via `get_recalibrate_quality_input`; the port models this as gated duplicate rules with the same outputs and exclusive `when` gates (`!consensus_activate` vs `consensus_activate`) |
| `annotate_umis` (mapping.smk UMI branch) + `get_markduplicates_input`/`get_markduplicates_extra` UMI branch | `mapping.oxoflow` `annotate_umis`/`mark_duplicates_umi` twins, gated on `umi_read` | upstream switches MarkDuplicates to the umi_tools-annotated BAM with `--BARCODE_TAG BX` when the samples.tsv `umi_read` column is set; the port models this as exclusive twins of the plain dedup rules (`umi_tools group`, `umi_tools` env), with the sorted-BAM index (`bam_index_sorted`) gated like its only consumer |
| `splitncigarreads` (mapping.smk) + `get_recalibrate_quality_input` RNA branch | `mapping.oxoflow` `splitncigarreads`/`bam_index_split`/`*_rna` twins, gated on `datatype = "rna"` | upstream inserts SplitNCigarReads and re-sources BQSR from the split BAM when the samples.tsv `datatype` column is `rna`; the port models this as `*_rna` twins of the BQSR chain, with the three-way gate (dna / rna / consensus) shared with `consensus.oxoflow` |
| `testcase.smk` debug module (`gather_observations`, `testcase`) | `testcase.oxoflow`, gated on `testcase_activate` + `testcase_locus` | upstream debug rules with no rule-all consumer (opt-in via invocation); the port freezes the caller wildcard to the two ported callers and `{locus}` to `config.testcase_locus`, the `directory()` output becomes a directory + `.completed` marker, and the `--obs tumor=` group alias is hardcoded like upstream `get_varlociraptor_obs_args` |
| `annotate_dgidb` | `annotation::annotate_dgidb`, gated on `dgidb_activate` + `annotation_selection` | upstream `get_final_selected_annotation` switches the annotated callset consumed by filtering and the final-calls chain; the port exposes the same selection as `config.annotation_selection` |
| `filter_offtarget_variants` (wrapper v2.3.2/bio/bcftools/filter, `params.extra=""`) | pass-through `bcftools filter -o/-O b` on the fixed calls; the `regions`/index inputs are declared (as upstream) so `get_target_regions` and the candidate indexes exist pre-scatter | the pinned wrapper consumes only `input[0]` (verified against its source); the actual target-region restriction is the `filter_group_regions` bedtools intersect below |
| `target_regions` list config | single BED path or a list of BED paths (`config.target_regions`, `len(...) > 0` gate) | upstream merges one or more files; the port merges all configured files with the same `sort -k1,1 -k2,2n | mergeBed` pipeline |
| `filter_group_regions` `get_filter_targets` (bedtools intersect) | exclusive `when`-gated twins per `regions_type`: `filter_group_regions_{expanded,covered}` (no target input, default) and `filter_group_regions_{expanded,covered}_targets` (target BED input, intersect) | byte-identical output; the upstream conditional input is modeled as twins so the default rule has no missing gated input and is never skipped as optional |
| upstream `pangenome_autoindex` has no memory flag (vg sizes for 1/2 of visible host RAM) | `config.pangenome_autoindex_mem` (default `""`): the shell splices `-M <value>` into `vg autoindex` only when set; empty leaves the executed command byte-identical with no `-M` flag | vg 1.73.0 has no cgroup `memory.max` awareness, so on a 1TB host it planned ~500G inside an 84G Slurm cgroup and was OOM-killed building the longread index; the optional knob lets bench deployments set `-M` without changing the default path |
| upstream always runs `pangenome_autoindex` on the pangenome graph | `config.skip_pangenome_autoindex` (default `false`): `when = "!config.skip_pangenome_autoindex"` gates the rule off; the five declared index outputs become `resources/` inputs of `mapping::map_reads_vg` and must be pre-staged there | vg 1.73.0 OOM-kills in the longread-minimizer phase inside the bench per-job 84G cgroup (plain and with `-M 60G`), so the index outputs are built once in a dedicated big-memory job and staged; default `false` leaves the plan identical to today |
| per-group `calling` column of `config/samples.tsv` | `[sample_groups.metadata] calling` on each group | fusions continuation rules gate on `wildcard.calling == "fusions" || "variants,fusions"` — the `calling.oxoflow` continuation, the `filtering.oxoflow` fusions FDR-control chain, and the fusions exports (`table::vembrane_table_fusions`, `report::process_fusion_call_tables`, `report::datavzrd_fusion_calls`); per upstream `get_control_fdr_input`, the fusions chain bypasses the annotation filter and consumes the raw fusions callset |
| `vembrane_table` (calling_type=fusions instance of the single wildcard rule) | `table::vembrane_table_fusions`, same `when` gate as the filtering fusions chain | the fusions instance of `get_vembrane_config` drops the ANN fields (fusions records carry no ANN annotation) and `INFO['EVENT']` (consumed by the partner pairing) — 23 columns, header/expr precomputed like the variants instance |
| `process_fusion_call_tables` arriba input (`expand` over the group's rna/fusions samples) | frozen to the default sample `results/arriba/SRR702070.fusions.annotated.tsv` (producer `fusion::annotate_exons`) | single fixture sample; with more than one fusions sample the port would need one rule per sample |
| `get_candidate_calls` for caller=arriba (UNFILTERED group concat) + `get_varlociraptor_params` (propagate-info-fields extra) | `calling::varlociraptor_preprocess_arriba`/`varlociraptor_call_arriba` consuming `results/candidate-calls/arriba/{group}/{group}.bcf` | command text identical; the arriba path has no scatter fan-out (no scatteritem) |
| `scatter_candidates`/`filter_group_regions` conditional inputs (Python `if config.get("target_regions", None)`) | exclusive `when`-gated twins on the same outputs: default (`target_regions` empty, fixed/covered/expanded inputs only), `scatter_candidates_freebayes_atomized` (atomize, no targets), and `*_targets` twins (targets set, target BED or offtarget-filtered BCF input) | engine has no conditional input list; `optional = "any"` was removed because engine 0.38 marks optional rules `skip: optional inputs missing` on a clean tree even when the inputs are planned outputs, while stale host outputs masked it; twins declare real dependencies and are scheduled on clean clones |
| `process_call_tables` conditional `population_db` input (`get_cleaned_population_db()`) | exclusive `when`-gated twins: `report::process_call_tables` (`!population_db_activate`, calls parquet only) and `report::process_call_tables_population` (`population_db_activate`, cleaned DB + index inputs, `--population-db` flag) | upstream returns `[]` while `population/db` is inactive and `results/population_db.cleaned.bcf(+.csi)` when active; the twin keeps the default input set unchanged and makes the active branch wait for `clean_population_db` + `bcf_index_cleaned_db` |
| upstream `get_target_regions` chr-strip (`awk '{sub("^chr","",$0); print}'`) | verbatim | target BEDs must be chr-less (Ensembl GRCh38 primary assembly); chr-prefixed files fail closed, exactly as upstream |
| `calling/atomize` + `params/freebayes/use_best_n_alleles` switches (Python params) | `config.calling_atomize` + `config.freebayes_use_best_n_alleles` (empty = unset) with exclusive `when`-gated twin rules | upstream picks the atomized candidate input and the preprocess extra `--atomic-candidate-variants` in Python (`get_fixed_candidate_calls`, `get_varlociraptor_params`); the port models the two exclusive branches as twin rules on the same outputs (atomize chain `candidate_calling::freebayes_atomize` → `freebayes_atomize_sort` (temporary file) → `scatter_candidates_freebayes_atomized` + `calling::varlociraptor_preprocess_freebayes_atomized`), default off — with the flag empty/off the plan is rule-identical to v6.10.0 (the `freebayes` rule just splices an empty string where the upstream format string splices `get_freebayes_use_best_n_alleles()`) |
| vembrane `{fmt,tsv|parquet}` wildcard + `vembrane table --output-fmt {fmt} ... --output {output}` (v6.11.0) | frozen to the `parquet` instance (`--output-fmt parquet`); the tsv/csv instance (`tables/activate`) stays unported like that switch | the parquet table is the only one consumed on the default path (datavzrd chain); both the variant and the fusions table rules, `process_call_tables`, `prepare_oncoprint` (gene/variant oncoprints + `color-domains.json`), the fusion join and the datavzrd variables files follow the parquet end-to-end; the v6.11.0 MAX_AF rename (`gnomad genome af`→`max population frequency`, `ANN['MAX_AF']`) and the default SWISSPROT column (`ANN['SWISSPROT']`, used by the AlphaMissense linkout) are included in the 35-column header/expression |
| `prepare_oncoprint` `min_recurrence` chi2 filter + shared color domains (`report/label_dependency/min_recurrence`, default config 5) | `--min-recurrence 5` argument, `--color-domains` output, `scripts/oncoprint.py` adopts the filtered-feature/`p-value dependency` index handling | the code lookup default is 1, the upstream default config sets 5 — frozen with a comment; `color-domains.json` is a declared input of `datavzrd_variants_calls` as upstream |
| somalier sample-swap detection chain (`somalier find-sites`/`extract`/`groups`/`relate`/`plot`, v6.11.0; opt-in from v6.12.0) | `qc::somalier_*` + `qc::plot_putative_sample_swaps`, gated on `config.sample_swaps_activate` (default `false`); the plot rule is a target only when the gate is on | shells verbatim; the script-API rules (samples sheet params) become argv ports with the frame-encoded JSON idiom; upstream `report()` category/subcategory/caption/labels annotations are report-decoration machinery the port has no counterpart for — plots ship as plain HTML (the `.rst` captions are not ported); env `envs/somalier.yaml` (somalier 0.3.7) updated, the orphaned upstream `envs/kmc.yaml` deletion adopted; upstream keeps the feature off because the somalier flow still reports a somalier-related failure |
| `workflow/envs/vembrane.yaml`: `- vembrane =2.6` (unpinned patch line, upstream #487) | `envs/vembrane.yaml`: `- bioconda::vembrane=2.6` | the unpinned patch line is intentional upstream and pulls the vembrane bug fixes; no deviation |
| `workflow/rules/taxonomic_profiling.smk` + `envs/ganon.yaml` + ganon plot/postprocess scripts + `taxonomic_profiling` config/schema (v6.13.0) | not ported | optional, sizeable branch; deferred. The same upstream commit changed the gated trimming rules from `temp()` to `pipe()` outputs and added vegafusion/vl-convert-python to `envs/pystats.yaml` for the ganon plot; oxo-flow has no Snakemake `pipe()` output equivalent (its `pipe = true` stages remote inputs), so the port's fastp rules keep regular outputs and the pystats additions ride with the deferred ganon plot |
| `mapping.smk` quote fix, `Snakefile` `min_version` bump (Snakemake 9.25.2), `CHANGELOG.md`, `.test/` configs | not ported | cosmetic; engine N/A (oxo-flow has no Snakemake min_version); changelog not a runtime artifact; test configs are upstream harness fixtures. The `calling/fdr-control/events/some_id/sort` default list (binned max vaf/impact/revel) IS ported: `report::process_call_tables` passes the upstream default `--sorting` list |
| `workflow/rules/vega.smk` `rule vg2svg` (`shell: "vl2svg {input} {output} 2> {log}"`, conda `../envs/vega.yaml` = `- vega-lite-cli =5.16`) | not ported | dead binding rule at the tag: no rule, config entry or report template in the whole tree requests a `{prefix}.svg`/`{prefix}.vl.json` (whole-tree grep at the tag — only vega.smk itself names those files), so the rule has no plan edge; the datavzrd label-sorting table is fed directly by the `prepare_oncoprint` outputs (`gene-oncoprint.parquet`, `label_sortings/`, `color-domains.json`, cf. the `prepare_oncoprint` row above); the vega-lite binding that does ride into the port is re-pinned in `envs/varlociraptor.yaml`, next row |
| `workflow/envs/varlociraptor.yaml`: `- varlociraptor =8.13.1`, `- vega-lite-cli =5.16`, `- bcftools =1.21` | `envs/varlociraptor.yaml`: same tool set with the vega-lite binding re-pinned to `- conda-forge::vega-lite-cli=6.4.3` | `5.16` is no longer on the channels (live `PackagesNotFoundError` on env setup, recorded in the env header comment); `6.4.3` is the remaining conda-forge build of the same binding as it co-ships with the varlociraptor CLI upstream; the varlociraptor pin follows upstream 8.13.1 and bcftools is unchanged |
| datavzrd report environment: wrapper `v9.18.1/utils/datavzrd` `environment.yaml`: `- datavzrd =2.74.0`, `- yte`, `- numpy`, `- pandas`, `- polars` | `envs/datavzrd.yaml`: `- conda-forge::datavzrd=2.71.0` plus exact pins `yte 1.9.5`, `numpy 2.3.5`, `pandas 2.3.3`, `polars 1.43.2`, `python 3.12.16` and the full exact linux-64 transitive closure; the three `datavzrd_*` report rules keep the wrapper CLI semantics via `scripts/datavzrd.py` | datavzrd is a conda-forge package (the bioconda prefix never had it) and the wrapper-era pin recorded in the env header comment (`2.70.0`) is gone from the channel (live `PackagesNotFoundError`), so the env pins the resolvable conda-forge build; the referenced wrapper tag pins `2.74.0` — recorded here because the general per-rule-conda row above claims "same packages, same pins" verbatim. The full closure is pinned so resolver drift cannot change the report environment |
| datavzrd spells resolved from `github.com/datavzrd/datavzrd-spells` at runtime (`vX.Y.Z/<category>/<spell>` urls in `resources/datavzrd/variant-calls-template.datavzrd.yaml`) | `config.datavzrd_spells_dir` (default `""`): when set, `scripts/datavzrd.py` rewrites every rendered spell `url` (`vX.Y.Z/<category>/<spell>` or equivalent `datavzrd-spells` raw url) to `<datavzrd_spells_dir>/<version>/<category>/<spell>/spell.yaml` after yte rendering and before invoking datavzrd; spells that use `custom-path` are materialized with absolute paths inside the spell dir (datavzrd joins a relative `custom-path` onto the spell url path for local files); default empty leaves the rendered YAML and online fetch unchanged | the live bench computes on an air-gapped node (no egress): `datavzrd` fails with `Failed to fetch spell from https://github.com/datavzrd/datavzrd-spells/raw/v1.2.2/med/clin-sig/spell.yaml: error sending request for url`; all four spells referenced by the template are staged locally under `BENCH_HOME/refdata/varlociraptor/datavzrd_spells/` |

## Test

```bash
bash test/run.sh
```

Runs `oxo-flow validate`, `oxo-flow lint`, a `dry-run` smoke check, a debug
scan for unexpanded wildcards, and focused config checks: the default
candidate filter must keep MODERATE+HIGH (both expanded commands), the default
FDR events must be `somatic_tumor_high somatic_tumor_medium` with no
`present`/`--as-artifact`, and setting `fdr_as_artifact = "present"` must
splice the flag into all eight default-path `control_fdr` rules; the default
`pangenome_autoindex_mem = ""` must leave the vg autoindex shell with an empty
memory guard (no `-M` flag), while `"60G"` splices `-M 60G` ahead of the
positional outputs/input; the default dry-run lists `ref::pangenome_autoindex`
while `skip_pangenome_autoindex = true` removes it from the plan and keeps
`mapping::map_reads_vg` scheduled.

Branch checks flip every gated config key into a temporary copy of
`main.oxoflow` and assert the branch joins the plan: `umi_read`,
`datatype = "rna"` (STAR alignment + split/BQSR twins, no vg giraffe),
`testcase_activate`/`testcase_locus`, `calling_atomize`, `sample_swaps_activate`,
`target_regions` (single path and list), `calling = "fusions"` with
`fusion_activate`, `trimming_activate`, `primers_activate` (single and paired
fastas), `maf_activate` (variants, fusions and combined calling modes),
`population_db_activate`, `plugins_activate`, `benchmarking_activate`
(executable leaves), `bwa_align_activate` (bwa route replaces vg giraffe for DNA and feeds
dedup), `consensus_activate`, `mutational_burden_activate` and
`mutational_signatures_activate`. The
default plan stays at 88 rules; the gated branches add their scheduled rules
without changing the default path.

`test/check_audit_contracts.py` statically asserts the G4 audit fixes
(annotation symbols, 35-column table header/expression with SWISSPROT, report
sorting and declared variables inputs, MAF MAX_AF/gating/targets, branch
targets, RNA STAR routing, primer/bwa `.fasta` contract and paired/single
branches, fail-closed shells and download helper, CADD variant URL, exact env
closures and removed unused envs, thread/resource alignment, and docs/metadata
drift). `test/test_audit_contracts.py` mutation-tests that checker by
reverting each fixed contract in a temporary copy and requiring failure.
`test/test_audit_fixes.py` executes deterministic fixtures for the annotation
filter, primer BED/BEDPE orientation, mutational-context validation/exit
status, sorting logic (when pandas is available), download helper success and
failure paths, and fail-closed shell behavior (MAF converter failure,
empty coding regions, failed delly download, Arriba version probing, and all
five bwa read-group rules through the TOML-unparsed shells with a bwa stub
that rejects literal tabs). `test/test_population_annotation.py` executes
`scripts/process-call-tables.py` end-to-end on a minimal indexed population
fixture (pysam + an in-process parquet I/O stub because pyarrow is not
installed locally) and asserts the `population` column values, the no-flag
default, unmatched positions, and rerun overwrite. `test/check_rendered_shells.py` reads the
engine-rendered `oxo-flow debug` output to assert escaped read-group tabs and
executes the rendered single/paired primer mapping shells against the tracked
tiny fixtures `test/fixtures/primers_fa1.fa` and `primers_fa2.fa`. When vembrane is on PATH,
`test/check_candidate_filter.py` runs the configured expression on the
upstream high/moderate/low fixture and asserts HIGH and MODERATE records
survive; otherwise it reports a skip.

Additionally, `test/check_rerun_guards.py` parses every module rule shell and asserts the `--rerun` overwrite/fail-closed
guards: all three VEP annotate rules carry `--force_overwrite`, stale
declared-output cleanup and `set -euo pipefail`; every `bcftools index`
invocation passes `-f`; `multiqc` passes `--force`; `scripts/datavzrd.py`'s
real `subprocess.run` argv list contains `--output <out> --overwrite-output`;
and `targetpath.mkdir` in `scripts/download_vep_plugins.py` uses
`parents=True, exist_ok=True` (checked via AST, not docstring text).
`test/test_rerun_guards.py` mutation-tests that checker by reverting the
datavzrd argv flag (docstring mention kept) and the plugin extraction `mkdir`
(earlier `outdir.mkdir` kept) in a temporary copy and requiring failure both
times. The rendered default debug commands are also checked for the VEP,
`bcftools index` and `multiqc` flags. CI runs the same script on every push.

## License

Apache-2.0. Copyright (c) 2026 oxo-flow-community. Upstream attribution in
[NOTICE.md](NOTICE.md); the upstream MIT license is included verbatim at
[LICENSE.upstream](LICENSE.upstream).
