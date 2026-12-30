# oxo-flow-varlociraptor — Small and structural variant calling with Varlociraptor

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-varlociraptor-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-varlociraptor-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-varlociraptor-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/oxo-flow-community/oxo-flow-varlociraptor/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-varlociraptor/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)

> Official port of [`snakemake-workflows/dna-seq-varlociraptor`](https://github.com/snakemake-workflows/dna-seq-varlociraptor) @ `v6.13.1` — same tool versions and equivalent analysis steps, invoked through oxo-flow; the port follows upstream's v6.13.1 pins (Varlociraptor 8.13.1, somalier 0.3.7, vembrane 2.6). Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

## Overview

Align paired-end short reads against the 1000 Genomes human pangenome with vg
giraffe, call candidate small and structural variants with freebayes and
delly, and get a scenario-driven somatic call set from Varlociraptor:
alignment properties are estimated, variants are called under a tumor scenario,
FDR is controlled per variant type (SNV/INS/DEL/MNV/BND/INV/DUP/REP), and the
calls are annotated with VEP and dbSNP, filtered, and rendered as interactive
datavzrd reports. Outputs include pangenome-aligned, deduplicated and
recalibrated BAMs, per-gene coverage tables, FDR-controlled and annotated
variant calls (BCF/VCF), the postprocessed variant table, and variant,
fusion-call and gene-coverage HTML reports.

You provide paired-end FASTQ files plus a sample id, group name, alias, platform
and purity; the bundled `test/fixtures/` data is a tiny synthetic fixture for
`validate`, `lint` and `dry-run`. Every path, read group, scenario and report
entry is parameterized from the `[config]` sample keys (`sample_id`,
`group_name`, `sample_alias`, `sample_platform`, `sample_purity`), so running on
your own data does not require editing the workflow modules.

## Installation

### 1. Install oxo-flow

Requires **oxo-flow >= 0.17.0** — the first release that expands
`{config.*}` placeholders in rule-level `envvars` (used by metadata
validation, custom-scenario path passing and QC metadata helpers). CI runs the
acceptance suite on the pinned release **v0.35.0**; the workflow has also been
validated on v0.38.0, and the metadata/scenario startup path is verified on
the stated minimum v0.17.0.
Install the pinned Linux release:

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/download/v0.35.0/oxo-flow-v0.35.0-x86_64-unknown-linux-gnu.tar.gz
tar xzf oxo-flow.tar.gz
sudo mv oxo-flow /usr/local/bin/
oxo-flow --version
```

Other platforms and newer releases are on the
[releases page](https://github.com/Traitome/oxo-flow/releases). A conda build is
available as `conda install -c bioconda oxo-flow-cli` (it may lag behind
releases).

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-varlociraptor.git
cd oxo-flow-varlociraptor
```

### 3. Requirements

- **Input reads (user-provided)** — paired-end FASTQ at
  `reads_dir/<sample_id>_1.fastq.gz` and `reads_dir/<sample_id>_2.fastq.gz`.
  The shipped default is the single tiny fixture sample `sample_id =
  "SRR702070"`, `group_name = "SRR702070_group"`, `sample_alias = "tumor"`,
  `sample_platform = "ILLUMINA"`, `sample_purity = 1.0`. One tumor sample per
  group is modelled; the matching normal is the scenario's `normal` sample
  (contamination fraction = `1.0 - sample_purity`). Override the sample keys in
  `main.oxoflow` or on the command line with `--arg` (see "Run on your own
  data"); the `[[sample_groups]]` block in `main.oxoflow` is the default sample
  domain used by `--samples` filtering and catalog tooling, not a source of
  output path names.
- **Reference data** — by default all reference resources are downloaded by
  the workflow into `resources/`: the GRCh38 primary assembly FASTA (Ensembl
  release 111) plus `.fai`/`.dict` indices, the Ensembl release 111 GTF
  annotation, the VEP cache and plugins (release 111), REVEL scores, the
  Ensembl known-variants VCFs, the HPRC v1.1 human pangenome graph, and delly's
  excluded-regions BED from pinned commit
  `c985b9fc51de8dcd058cc053c564b5de9fe912a6`
  (`excludeTemplates/human.hg38.excl.tsv`, 84394 bytes, sha256
  `caef8593f82f513694ae41b429680eab8abe39c057a119dae7760715aef006ee`).
  The downloads require outbound network access to ensembl.org, zenodo.org, the
  AWS human-pangenomics bucket and raw.githubusercontent.com; see
  "Offline / pre-staged references" to supply pre-downloaded copies.
- **Compute** — up to 24 threads / 32 GB per rule on the default path
  (freebayes candidate calling: 24 threads with a 24-way freebayes-parallel
  split and `bcftools view --threads 23`; vg giraffe mapping: 24 threads and
  `samtools view --threads 23`; pangenome autoindex: 24 threads; samtools sort:
  16 threads / 32G; Varlociraptor calling: 8G; consensus/bam-name sorting:
  16 threads / 64G when the gated branches are on). Shell thread counts match
  the declared resources, so a run stays inside `--max-threads`; the engine
  refuses a plan whose declared threads exceed that cap. Run with `-j 8` or
  higher, or `--max-threads 24 -j 1` on a single large node.
- **Tools and environments** — pinned conda environments under `envs/`
  (declared per rule via `[rules.environment]`); no containers are used.
  conda or mamba is required at runtime. `oxo-flow run` creates each
  file-backed conda environment on first use as a content-addressed
  `<name>-<hash8>` (sha256 of the YAML, first 8 hex characters) and reuses it
  thereafter; no manual activation is needed. `oxo-flow env list main.oxoflow`
  lists the resolved environments per rule and `oxo-flow env check main.oxoflow`
  verifies the conda/mamba backend and spec readiness. For pre-staged or
  offline hosts, build the same content-addressed environments ahead of time
  from the `envs/*.yaml` specs and pass `--skip-env-setup` only once every
  declared environment exists. `envs/vep.yaml` pins `ensembl-vep=115.2` (the
  upstream v6.13.1 wrapper environment) while the annotation and cache rules
  target the Ensembl release **111** cache/plugins (upstream `ref.release:
  111`); that binary/cache pairing is upstream-faithful, not a port deviation.
- **Python / PyYAML (pinned conda env)** — `metadata::validate_metadata`
  (`python3 scripts/validate_metadata.py`, standard library only) and
  `calling::render_scenario` (`python3 scripts/render_scenario.py`) run in
  the shared pinned conda environment `envs/python.yaml`
  (`conda-forge::python=3.12.16` + `conda-forge::pyyaml=6.0.5`), built and
  activated by the engine as a content-addressed conda environment like
  every other rule environment. PyYAML provides scenario validation on every run
  (both the generated default scenario and custom scenario files are validated
  before writing/copying). Workflow rules do **not** require a host `python3` or
  `python3-yaml`; only running the repository unit-test suite itself
  (`test/*.py` imports `render_scenario.py` and `yaml` on the interpreter
  launching `test/run.sh`) needs PyYAML on that test-runner Python. Every
  other rule invoking Python (`scripts/datavzrd.py`, the somalier helpers,
  table/primer/metadata helpers) likewise declares and runs in a pinned
  conda environment (`envs/datavzrd.yaml`, `envs/pystats.yaml`,
  `envs/vep_plugins.yaml`, `envs/python.yaml`).
- **Disk** — the reference downloads under `resources/` are large (pangenome
  graph ~4.2 GB, known-variants VCF ~12 GB, VEP cache ~26 GB, genome ~3 GB and
  annotation ~1.4 GB unpacked; about 44 GB compressed / 50 GB unpacked total,
  plus about 46 GB for the five pangenome Giraffe index outputs when
  pre-built). `results/` grows with BAMs, BCFs, tables and reports.

### 4. Offline / pre-staged references

Stage the reference files once in a directory you control (referred to here as
`REFDATA_DIR`) and point the workflow at them. The `ref::` rules declare the
exact `resources/...` paths they consume (see the `output =` lines in
`modules/ref.oxoflow`); place or symlink the staged files at those paths
inside your checkout, then run:

```bash
export REFDATA_DIR=/path/to/staged/varlociraptor

oxo-flow run main.oxoflow -j 8 \
  --arg reads_dir=/data/reads \
  --arg sample_id=NA12878 --arg group_name=NA12878_group \
  --arg skip_ref_downloads=true \
  --arg skip_pangenome_autoindex=true \
  --arg delly_excluded_regions=$REFDATA_DIR/human.hg38.excl.tsv \
  --arg datavzrd_spells_dir=$REFDATA_DIR/datavzrd_spells
```

- `skip_ref_downloads=true` skips the genome, annotation, pangenome, VEP
  cache/plugins, REVEL and known-variants download rules; provide those files
  at the declared `resources/` paths.
- `skip_pangenome_autoindex=true` skips `vg autoindex` when the five Giraffe
  index outputs (`resources/pangenome.homo_sapiens.GRCh38.{dist,
  shortread.withzip.min,longread.withzip.min,shortread.zipcodes,
  longread.zipcodes}`) were pre-built elsewhere. On a memory-capped host,
  `--arg pangenome_autoindex_mem=60G` passes `-M 60G` to `vg autoindex`
  instead of skipping it.
- `delly_excluded_regions=/abs/path/human.hg38.excl.tsv` copies a local copy
  of delly's excluded-regions BED to `results/regions/human.hg38.delly_excluded.bed`
  with no network access; the default offline failure message names this key.
- `datavzrd_spells_dir` points at a staged spells tree laid out as
  `<version>/<category>/<spell>/spell.yaml` (the four spells used by the report
  template are `v1.2.2/med/clin-sig`, `v1.2.2/logic/boolean`,
  `v1.5.0/med/alleles`, `v1.6.0/stats/p-value`), so reports render without
  network access.

## Usage

### Quick start with the bundled fixtures

```bash
# 1. Validate and lint the workflow
oxo-flow validate main.oxoflow
oxo-flow lint main.oxoflow        # warnings are acceptable; errors are not

# 2. Preview the default plan (the shipped fixtures are the default config)
oxo-flow dry-run main.oxoflow --samples first:1

# 3. Select one rule's expanded command to inspect paths/settings
oxo-flow debug main.oxoflow --rule calling::render_scenario
```

The bundled `test/fixtures/raw/SRR702070_{1,2}.fastq.gz` reads are tiny
synthetic fixtures: `validate`, `lint` and `dry-run` work offline without any
downloads, but a real `run` of the default config downloads the reference data
(tens of GB, see Requirements) and builds the conda environments. Use the
fixtures with staged references or run on your own data as below.

### Run on your own data

1. Put paired-end reads at
   `<reads_dir>/<sample_id>_1.fastq.gz` and
   `<reads_dir>/<sample_id>_2.fastq.gz`.
2. Pick a group name, sample alias, platform and purity. `sample_alias` is the
   VCF/report sample name and is substituted into the default scenario
   alongside a matching `normal` sample (the shipped default is `tumor`; any
   alias matching `^[A-Za-z0-9_][A-Za-z0-9_-]*$` works, including numeric or
   keyword aliases such as `123` or `true`, which are emitted as quoted YAML
   string keys). `sample_purity` is in `[0, 1]` and sets the scenario's
   contamination fraction to `1.0 - sample_purity`. Metadata values are
   validated fail-closed: `sample_id`, `group_name`, `sample_alias` must match
   `^[A-Za-z0-9_][A-Za-z0-9_-]*$` (a letter, digit or underscore first, then
   letters/digits/underscore/hyphen; the port rejects the leading hyphen that
   upstream `samples.schema.yaml` permits so values can never parse as CLI
   options), `sample_platform` must be one of the upstream
   `samples.schema.yaml` platform enum (`CAPILLARY`, `LS454`, `ILLUMINA`,
   `SOLID`, `HELICOS`, `IONTORRENT`, `ONT`, `PACBIO`) or the documented port
   extensions `DNBSEQ`/`MGI`, `sample_purity` must be in `[0, 1]`, and
   `datatype`/`calling`/`umi_read` must use the values listed in
   Configuration. Invalid values (spaces, quotes, leading hyphens, unsupported
   enums) fail closed: normally in `metadata::validate_metadata` with a clear
   error before any other rule spawns; some invalid overrides can fail even
   earlier in engine preflight (for example changing `sample_id` makes the
   derived fixture FASTQ inputs missing), which is also fail-closed.
3. Preview and run with `--arg` overrides:

```bash
# Example dataset: /data/reads/NA12878_1.fastq.gz and _2.fastq.gz
oxo-flow dry-run main.oxoflow \
  --arg reads_dir=/data/reads \
  --arg sample_id=NA12878 \
  --arg group_name=NA12878_group \
  --arg sample_alias=sampleA \
  --arg sample_platform=ILLUMINA \
  --arg sample_purity=0.8 \
  --arg datatype=dna \
  --arg calling=variants

oxo-flow run main.oxoflow -j 8 \
  --arg reads_dir=/data/reads \
  --arg sample_id=NA12878 \
  --arg group_name=NA12878_group \
  --arg sample_alias=sampleA \
  --arg sample_platform=ILLUMINA \
  --arg sample_purity=0.8 \
  --arg datatype=dna \
  --arg calling=variants

# Validate the primary outputs
ls -l results/dedup/NA12878.bam \
      results/final-calls/NA12878_group/NA12878_group.some_id.variants.fdr-controlled.bcf \
      results/tables/NA12878_group/NA12878_group.some_id.variants.postprocessed.fdr-controlled.parquet \
      results/datavzrd-report/all.some_id.variants.fdr-controlled/index.html
```

The same overrides can be edited directly in `main.oxoflow` under `[config]`.
`--arg KEY=VALUE` and positional `KEY=VALUE` are equivalent; keep run flags
(`-j`, `--max-threads`, `--profile`) before positional overrides. Default
fixture values (`SRR702070`, `SRR702070_group`, `tumor`, `ILLUMINA`, purity
1.0) are used when a key is omitted.

Useful per-sample branches:

- **Fusions**: `--arg calling=fusions --arg fusion_activate=true` (or
  `calling=variants,fusions` to keep both the variant and fusion outputs). The
  fusion report reads the arriba annotations for `sample_id` and the group
  tables for `group_name`.
- **RNA**: `--arg datatype=rna` routes DNA alignment from vg giraffe to STAR
  plus GATK SplitNCigarReads and a split-BAM BQSR chain.
- **UMI**: `--arg umi_read=fq1` (or `fq2` / `both`, the upstream
  `samples.schema.yaml` enum for which read carries the UMI) enables
  `umi_tools group` and Picard `--BARCODE_TAG BX`. **Limitation:** this port
  currently ignores the specific value (all non-empty values switch the UMI
  branch on), hardcodes the `BX` barcode tag, and does **not** implement
  upstream's fastp UMI extraction (`--umi --umi_loc ... --umi_len`, no
  `umi_len` key). Input reads must already carry UMIs in read names in the
  colon-separated form expected by `umi_tools group --umi-separator :`
  before mapping; values outside `""`, `fq1`, `fq2`, `both` are rejected by
  `metadata::validate_metadata`.
- **Custom scenario**: a non-empty `--arg scenario_file=/path/scenario.yaml`
  is checked by a conservative Varlociraptor preflight and copied verbatim to
  `results/scenarios/<group_name>.yaml`; Varlociraptor itself remains the
  canonical runtime parser. The preflight validates YAML syntax, the Scenario/
  Sample/Species/Contamination schema, event/expression formulas against the
  `formula.pest` grammar (including the literal `l2fc(` prefix, with no inline
  whitespace/comment before `(`), VAF universe strings/maps, inheritance
  variants, u32 ploidy values and duplicate keys. Formula parsing is linear in
  input size and enforces a conservative maximum nesting depth of 10
  parenthesized/negated levels (upstream pest grows ~3^depth: debug probe
  depth 12 ~4.7s and depth 13 ~13.8s, so deeper inputs fail closed quickly
  before canonical parsing can stall). Top-level keys are limited to
  `expressions`, `events`, `samples` and `species`;
  unknown fields, YAML merge keys (`<<`), UTF-8 BOMs and duplicate
  fields/keys are rejected because yaml-rust 0.4.5 / serde_yaml 0.8 do not
  skip BOMs or apply merge keys, deserialize into `deny_unknown_fields`
  structs, and reject duplicate struct fields. Explicit `null` is accepted for
  optional fields (`contamination`, `universe`, `ploidy`, `inheritance`,
  `sex`, `species`, rates); a plain empty value (`field:`) is also None,
  while a quoted empty string stays a string and is type-checked normally.
  Scalar forms follow serde_yaml 0.8.26 rather than PyYAML's YAML 1.1
  coercions: plain lowercase `true`/`false` are the only booleans (quoted
  `"true"`, `True`, `yes`, `on`/`off` are rejected where a boolean is
  expected), numbers/ploidy reject quoted strings and YAML 1.1 spellings
  (`02`, `1_0`) while accepting YAML 1.2 `0x`/`0o`/`0b` integers (including
  Rust `from_str_radix` forms such as `0x+10`), rejecting u128/i128-only
  integers in f64 fields, and accepting `.inf`/`.nan` floats; `resolution`
  must parse as a Rust `f64` string (so `" 0.01 "` and `"0_01e-1"` are
  rejected). Explicit YAML scalar tags (`!!str`, `!!bool`, ...) are rejected
  fail-closed. Shared inline
  anchors/aliases, multi-line flow mappings, comments and document markers
  remain accepted; cyclic mappings, malformed YAML and complex non-scalar keys
  are rejected with clean validation errors. Deliberate fail-closed
  restrictions beyond serde_yaml are documented here: sample/event/expression
  keys and universe/ploidy contig/sex keys must resolve as strings, formula
  identifiers cannot contain embedded spaces or comments, inheritance payloads
  must be complete without extra fields or empty names (sample-name fields
  must be string scalars), structs must use mapping form (e.g. `species: []`
  is rejected), contamination `by` must be a non-empty name and `fraction`
  finite in `[0, 1]`, and duplicate map keys are rejected.
  Sample and event keys must be YAML strings: sample keys must be exactly
  `sample_alias` and `normal` (quote numeric/keyword aliases such as `"123"`
  or `"true"`), and the six upstream default events (`somatic_tumor_low`,
  `somatic_tumor_medium`, `somatic_tumor_high`, `somatic_normal`,
  `germline_hom`, `germline_het`) are required because the variant/fusion
  table and MAF retain lists are fixed to them; `sample_purity` is still
  validated in `[0, 1]` even when a custom file is supplied. Rejecting an
  unquoted numeric/boolean sample or event key is a port constraint:
  serde_yaml's direct `deserialize_str` would coerce such a key to a string,
  while the port requires an unambiguous string key. With the empty default,
  the scenario is rendered from `sample_alias` and `sample_purity` (the
  upstream `config/scenario.yaml` template), quoting generated sample keys
  whenever needed to stay a YAML string. A reference rendering for the default
  values is kept at `resources/scenarios/SRR702070_group.yaml`. The renderer
  script and the configured custom file are declared rule inputs (`input` +
  `expand_inputs`), so editing either invalidates and reruns
  `calling::render_scenario` without
  `--rerun`; no empty input path is declared (when `scenario_file` is empty
  the engine logs an advisory for the inactive `expand_inputs` pattern).
  `scenario_file` is passed via a rule envvar with `--scenario-file=VALUE`, so
  paths with spaces, quotes or a leading hyphen reach argparse safely instead
  of failing as an option or shell syntax error.
- **Targeted panel / offline references**: see `target_regions` in
  Configuration and "Offline / pre-staged references" above.

## Configuration

All keys live in `[config]` in `main.oxoflow` and can be overridden with
`--arg KEY=VALUE`. `[workflow]` only carries the workflow metadata; sample
paths are driven by the `[config]` keys below.

### Input, sample metadata and reference/offline settings

| config key | default | notes / units |
|---|---|---|
| `reads_dir` | `test/fixtures/raw` | directory containing `{sample_id}_1.fastq.gz` and `{sample_id}_2.fastq.gz` (paired-end) |
| `sample_id` | `SRR702070` | sample identifier in FASTQ names, every `results/`/`logs/` path, read groups and reports |
| `group_name` | `SRR702070_group` | sample group name in group-level paths and reports |
| `sample_alias` | `tumor` | sample alias in the scenario, VCF sample columns, report tables and MAF |
| `sample_platform` | `ILLUMINA` | sequencing platform written to read-group `PL` fields and sample metadata; upstream enum (`CAPILLARY`, `LS454`, `ILLUMINA`, `SOLID`, `HELICOS`, `IONTORRENT`, `ONT`, `PACBIO`) plus port extensions `DNBSEQ`/`MGI` |
| `sample_purity` | `1.0` | tumor purity in `[0, 1]`; scenario contamination fraction = `1.0 - purity` |
| `scenario_file` | `""` | optional hand-authored scenario YAML conservatively preflight-validated (YAML/schema, top keys `expressions`/`events`/`samples`/`species`, raw serde_yaml-style scalar forms, formulas/universes, inheritance/ploidy, shared aliases, duplicate keys; no BOM/merge keys/unknown fields/explicit scalar tags/cyclic aliases) and copied verbatim to `results/scenarios/{group_name}.yaml`; Varlociraptor remains canonical runtime parser; requires string sample keys `sample_alias` + `normal` and the six default events; empty renders the default from `sample_alias`/`sample_purity` |
| `skip_ref_downloads` | `false` | `true` when reference databases are pre-placed at the `ref::` resource paths |
| `skip_pangenome_autoindex` | `false` | `true` skips `ref::pangenome_autoindex`; the five Giraffe index files must be staged at the declared `resources/pangenome.homo_sapiens.GRCh38.*` paths |
| `delly_excluded_regions` | `""` | local copy of delly's excluded-regions BED; empty downloads the file pinned to commit `c985b9fc…`; a local path copies to `results/regions/human.hg38.delly_excluded.bed` without network |
| `pangenome_autoindex_mem` | `""` | optional `vg autoindex -M <value>` target (e.g. `"60G"`); empty omits `-M` |
| `datavzrd_spells_dir` | `""` | optional local spells tree (`<version>/<category>/<spell>/spell.yaml`); empty uses the online datavzrd spell fetch |

`sample_id`, `group_name` and `sample_alias` must match
`^[A-Za-z0-9_][A-Za-z0-9_-]*$` (must start with a letter, digit or underscore;
upstream `samples.schema.yaml` also admits a leading hyphen, which the port
rejects for CLI safety), `sample_platform` must be an upstream platform enum
value or the documented `DNBSEQ`/`MGI` extension, and `sample_alias` cannot be
`normal` (reserved for the scenario's matching normal).
`metadata::validate_metadata` runs first and rejects empty/unsafe identifiers,
leading-hyphen values, out-of-range or non-finite purity, reserved aliases and
unsupported enums before any other rule spawns. Because this is a runtime
rule, `oxo-flow dry-run` only previews the plan; validation executes on
`oxo-flow run` (including every targeted rule, which waits on it). Some invalid
overrides fail even earlier in engine preflight when derived inputs are
missing (e.g. `sample_id` changes the expected FASTQ paths); that is also
fail-closed but does not reach the metadata validation log.

### Calling, filtering and deduplication

| config key | default | notes / units |
|---|---|---|
| `datatype` | `"dna"` | `dna` uses vg giraffe (or bwa with `bwa_align_activate`); `rna` routes to STAR + SplitNCigarReads/BQSR twins |
| `umi_read` | `""` | upstream enum `""`, `fq1`, `fq2`, `both`; non-empty enables `umi_tools group` + Picard `--BARCODE_TAG BX` (port limitation: value is validated but treated as an on/off switch, tag hardcoded `BX`, no fastp UMI extraction/`umi_len`; reads must already carry colon-separated UMIs in read names) |
| `calling` | `"variants"` | `variants`, `fusions`, or `variants,fusions`; `fusions` re-wires calling to arriba candidates and needs `fusion_activate=true` |
| `target_regions` | `""` | one BED path (or list in `main.oxoflow`); merged/chr-stripped and intersected into regions and candidate filtering; empty = whole genome |
| `candidate_filter` | `ANN['IMPACT'] in ['MODERATE', 'HIGH']` | vembrane expression selecting freebayes/delly candidates for Varlociraptor |
| `freebayes_min_alternate_count` | `2` | freebayes `--min-alternate-count`; upstream uses `1` with consensus reads |
| `freebayes_use_best_n_alleles` | `""` | optional freebayes `--use-best-n-alleles N`; empty uses freebayes' default |
| `calling_atomize` | `false` | `true` adds freebayes atomization (`bcftools norm --atomize` + sort) and `--atomic-candidate-variants` |
| `fdr_events` | `somatic_tumor_high somatic_tumor_medium` | space-separated Varlociraptor events for FDR control |
| `fdr_as_artifact` | `""` | optional `--as-artifact <event>` spliced into every `control_fdr` rule |
| `markduplicates_extra` | `""` | extra Picard MarkDuplicates arguments; upstream uses `--TAG_DUPLICATE_SET_MEMBERS true` with consensus reads |
| `annotation_selection` | `db_annotated` | annotated callset consumed downstream: `db_annotated`, `dgidb_annotated` (with `dgidb_activate=true`), or `vep_annotated` |
| `dgidb_activate` | `false` | run DGIdb annotation of the final calls; pair with `annotation_selection = "dgidb_annotated"` |

### Gated branch modules (all off by default)

| config key | default | notes |
|---|---|---|
| `trimming_activate` | `false` | SRA download (`fasterq-dump`) + fastp trimming; trimmed mates feed mapping |
| `primers_activate`, `primers_fa1`, `primers_fa2` | `false`, `""`, `""` | fgbio primer assignment/trimming; set `primers_fa1` (and `primers_fa2` for paired panels); trimmed BAM feeds primer-aware BQSR twins |
| `maf_activate` | `false` | vcf2maf.pl MAF export for variants and (with `calling=fusions`) fusions |
| `population_db_activate`, `population_db_path`, `population_db_alias`, `population_db_fdr`, `population_db_events` | `false`, `resources/population_db.variants.bcf`, `""`, `0.05`, `somatic_tumor_high,somatic_tumor_medium` | population-db filter/update; events comma-joined; `population_db_alias` empty follows `sample_alias` (a non-empty value must equal `sample_alias` in this single-sample port) |
| `bwa_align_activate` | `false` | bwa index + align + sort/dedup twins replace vg giraffe for DNA (`datatype = "rna"` still uses STAR) |
| `mutational_burden_activate`, `mutational_burden_events` | `false`, `somatic_tumor_low,somatic_tumor_medium,somatic_tumor_high` | covered coding sites + burden curve/hist; events comma-joined |
| `mutational_signatures_activate` | `false` | COSMIC v3.4 signature fitting + plots (uses `sample_alias`/`group_name`) |
| `sample_swaps_activate` | `false` | somalier putative sample-swap chain and plots |
| `benchmarking_activate` | `false` | CHM1 benchmark executable leaves (download, eval kit, chromosome map); the CHM sample vertical slice is not ported |
| `consensus_activate` | `false` | fragment-consensus read collapse + re-mapping (needs bwa index; combine with `markduplicates_extra` and `freebayes_min_alternate_count = 1`) |
| `plugins_activate`, `cadd_build`, `cadd_version`, `cadd_variant_type` | `false`, `GRCh38`, `v1.7`, `snv` | CADD score download for VEP; `snv` downloads `whole_genome_SNVs.tsv.gz`, `indels` downloads `gnomad.genomes.r4.0.indel.tsv.gz` |
| `fusion_activate` | `false` | STAR + Arriba fusion candidate calling; combine with `calling=fusions` |
| `testcase_activate`, `testcase_locus`, `varlociraptor_call_extra` | `false`, `""`, `""` | render a Varlociraptor testcase directory for both callers (`testcase_locus` e.g. `chr1:1000-2000`) |

Fixed upstream defaults kept in the modules: event id `some_id`, FDR threshold
`0.05` and mode `local-smart`, VEP cache/plugins `resources/vep/{cache,plugins}`,
REVEL `resources/revel_scores.tsv.gz`, dbSNP `resources/variation.vcf.gz`, and
the datavzrd report templates. The variant table has 35 columns including
`SWISSPROT` and `MAX_AF`.

## Outputs and QC map

All outputs are written under `results/`; `<sample_id>`, `<group_name>` and
`<sample_alias>` are the configured values (defaults `SRR702070`,
`SRR702070_group`, `tumor`). `logs/` mirrors the rule log paths. Representative
paths on the default path:

| area | primary paths |
|---|---|
| merged reads | `results/merged/<sample_id>_R1.fastq.gz`, `_R2.fastq.gz` |
| alignment and BAMs | `results/mapped/vg/<sample_id>.raw.bam`, `.bam`, `.sorted.bam`, `.sorted.bai` (giraffe); `results/recal/<sample_id>.{bam,bai}`; `results/dedup/<sample_id>.{bam,bai}` (bwa uses `results/mapped/bwa/`, STAR `results/mapped/star/`) |
| read and alignment QC | `results/qc/fastqc/<sample_id>/lane1.fq{,1,2}_fastqc.{html,zip}`; `results/qc/<sample_id>.bam.{idxstats,stats}`; `results/qc/dedup/<sample_id>.metrics.txt`; `results/qc/multiqc/<group_name>.html` |
| regions and coverage | `results/regions/<group_name>/<sample_id>.mosdepth.{summary,global.dist,region.dist}.txt`, `.regions.bed.gz`, `.quantized.bed.gz`; `results/regions/<group_name>.{expanded_regions,covered_regions}.bed`; `results/regions/human.hg38.delly_excluded.bed`; `results/coverage/<group_name>.csv` |
| candidates and observations | `results/candidate-calls/{freebayes,delly}/{filtered/,}<group_name>/<group_name>.0.bcf`; `results/observations/{freebayes,delly}/<group_name>/<sample_id>.0.bcf` |
| scenario | `results/scenarios/<group_name>.yaml` |
| Varlociraptor calls | `results/calls/varlociraptor/{freebayes,delly}/<group_name>/<group_name>.0.bcf`; fusions `results/calls/varlociraptor/<group_name>/<group_name>.fusions.0.bcf` |
| annotation and filtering | `results/calls/{vep_annotated,db_annotated,dgidb_annotated}/<group_name>/<group_name>.variants.0.bcf`; `results/final-calls/<group_name>/<group_name>.some_id.variants.fdr-controlled.bcf`; per-type FDR calls under `results/calls/fdr-controlled/<group_name>/some_id/`; fusions chain under `results/final-calls/<group_name>/` |
| variant/fusions tables | `results/tables/<group_name>/<group_name>.some_id.variants.{fdr-controlled,postprocessed.fdr-controlled}.parquet`; `results/tables/<group_name>/<group_name>.some_id.fusions.{fdr-controlled,joined.fdr-controlled}.parquet`; `results/tables/oncoprints/all.some_id/{gene-oncoprint.parquet,color-domains.json,label_sortings/,variant-oncoprints/}` |
| interactive reports | `results/datavzrd-report/all.some_id.variants.fdr-controlled/index.html`; `results/datavzrd-report/<group_name>.coverage/index.html`; `results/datavzrd-report/all.some_id.fusions.fdr-controlled/index.html` (fusions mode) |
| gated branches | `results/maf/<group_name>/…maf`, `results/population/<group_name>.variants.filtered.bcf`, `results/mutational-burden` / `results/mutational_signatures` / `results/plots/`, `results/somalier/all.{samples,pairs}.tsv`, `results/testcases/<group_name>/…`, `results/primers/`, `results/trimmed/<sample_id>.trimmed.bam`, `results/consensus/` |

**QC checklist before trusting calls:** inspect
`results/qc/multiqc/<group_name>.html` (FastQC, alignment stats, dedup
metrics), `results/qc/dedup/<sample_id>.metrics.txt` (duplication and library
complexity), `results/regions/<group_name>/<sample_id>.mosdepth.summary.txt`
and coverage CSV (depth on target/genes), the per-type FDR counts under
`results/calls/fdr-controlled/<group_name>/some_id/`, and the final
`results/datavzrd-report/all.some_id.variants.fdr-controlled/index.html`
(sample alias, purity, event probabilities and linkouts). Confirm
`results/scenarios/<group_name>.yaml` carries the expected sample key and
contamination fraction, and that `<sample_alias>` appears in the VCF sample
column and report columns.

## Gated branch modules

The upstream branch modules are ported under `modules/`, each gated by a
`[config]` key (all default `false`, so the default plan is unchanged):

| module | upstream rules | notes |
|---|---|---|
| `modules/trimming.oxoflow` | SRA download + fastp | uses `config.sample_id` as the SRA accession; trimmed mates feed mapping; leaf outputs are targets |
| `modules/primers.oxoflow` | fgbio primer flow | panel frozen to `uniform`; needs bwa index; supports single (`primers_fa1`) and paired (`primers_fa1` + `primers_fa2`) branches; trimmed BAM feeds primer-aware BQSR twins |
| `modules/maf.oxoflow` | vcf2maf.pl export | variants/fusions pairs gated on `config.calling`; targets when `maf_activate` is on; uses `config.sample_alias` / `config.group_name` for `--vcf-tumor-id` / `--tumor-id` |
| `modules/population.oxoflow` | population-db filter/update + `gather_annotated_calls` | database path read as-is; feeds `report::process_call_tables_population` when `population_db_activate` is on |
| `modules/plugins.oxoflow` | CADD download | REVEL rules are already in `ref.oxoflow` |
| `modules/benchmarking.oxoflow` | CHM1 benchmark (8 rules) | executable download/eval-kit/chromosome-map leaves are targets; the CHM sample vertical slice is not ported |
| `modules/mapping_bwa.oxoflow` | bwa index + align | `.fasta`-suffixed index names; feeds bwa sort/dedup twins in `mapping.oxoflow` |
| `modules/burden_signatures.oxoflow` | mutational burden + signatures | 20 VAF thresholds (5..100 step 5); uses `config.sample_alias` and `config.group_name` |
| `modules/consensus.oxoflow` | consensus-read calling flow (10 rules) | consensus collapse + re-mapping + BQSR; needs bwa index |
| `modules/fusion.oxoflow` | star_arriba candidate calling | STAR/Arriba candidates for `config.sample_id`; with `calling` including fusions continues into `calling::*_arriba` and the fusions FDR/table/report chain |
| `modules/testcase.oxoflow` | `testcase.smk` debug module | renders `results/testcases/<group_name>/{freebayes,delly}/<locus>`; opt-in, no default consumer |

Further gates inside the default-path modules: `target_regions`,
`calling` (fusions continuation), `dgidb_activate`/`annotation_selection`
(`modules/annotation.oxoflow`),
`sample_swaps_activate` (somalier chain), `umi_read`, `datatype = "rna"`,
`calling_atomize`, and `fdr_as_artifact`.

## Supported branches and known limitations

- **Scope** — the port models one tumor sample per group with the upstream
  default tumor scenario (`somatic_tumor_high` + `somatic_tumor_medium` events,
  FDR 0.05, mode `local-smart`); multi-sample groups and matched normal BAMs
  are not modelled. The default configuration executes 89 rules (88 workflow rules plus
  `metadata::validate_metadata`); the full workflow definition validates at
  **215 rules** / **699 dependencies**
  (gated branches add rules when enabled).
- **Single chunk** — upstream `scatter.calling(16)` is collapsed to
  `scatteritem=0` (one callset), gathered into the same final BCFs; upstream
  conditional inputs are modelled as exclusive `when`-gated twins.
- **Not ported** — ganon taxonomic profiling (v6.13.0 optional branch), the
  CHM1 sample vertical slice of the benchmarking module, the Snakemake
  `pipe()` trimming-output optimization (the port keeps regular trimmed files),
  the vembrane `tsv/csv` table instance (the parquet table used by the report
  is ported), and `filter_odds` (not reachable on the default path). The
  upstream `vg2svg` and dead tool bindings are not ported.
- **Tool routing** — default DNA alignment uses vg giraffe (upstream's
  multi-mapper); `bwa_align_activate` switches DNA to bwa; `datatype = "rna"`
  uses STAR + SplitNCigarReads; a non-empty `umi_read` adds `umi_tools group`
  and `--BARCODE_TAG BX` dedup (no fastp UMI extraction; see the UMI branch
  limitation above). Read-group
  `PL` uses `sample_platform`; thread budgets are fixed at 24 (mapping/calling)
  or 16 (sorting/consensus) to stay inside typical node allocations rather
  than upstream's 64/96. Rerun-safe overwrite flags are passed to VEP,
  `bcftools index`, MultiQC, datavzrd and the VEP plugin extractor.
- **Report** — single-group runs have no oncoprint views; the label-sorting
  table, variant/fusion/coverage reports, SWISSPROT column and
  ProtVar/DECIPHER/AlphaMissense linkouts are ported. The variables templates
  substitute `config.calling`; the fusion report template is gated on
  `calling` including fusions, so its prior baseline render corresponds to
  `calling=fusions` (variant-calls and gene-coverage default renders match the
  shipped defaults directly). VEP binary 115.2 is paired with the Ensembl
  release 111 cache/plugins as upstream.
- **Reproducibility** — delly's excluded-regions BED is pinned to delly commit
  `c985b9fc51de8dcd058cc053c564b5de9fe912a6` (sha256
  `caef8593f82f513694ae41b429680eab8abe39c057a119dae7760715aef006ee`) and
  can be replaced by a staged copy via `delly_excluded_regions`. Reference
  downloads remain network-dependent unless pre-staged; pangenome autoindex
  memory is controllable with `pangenome_autoindex_mem`.
- **Verification scope** — the default path was live-tested with oxo-flow
  0.35.1 on the fixtures with staged references; the current revision is
  validated with `oxo-flow validate`/`lint`/`dry-run`/`debug` (default and
  gated branches, including oxo-flow 0.38.1 on the bench host) and executed
  offline tests; CI runs `test/run.sh` on pinned v0.35.0 and probes the
  documented minimum v0.17.0 metadata/scenario startup path. Gated branch
  modules are exercised by planning/contract, executed rendered-shell stub
  tests (all 12 gated/secondary modules, 77 rules) and targeted fixtures,
  not by a full live run of every branch. All 77 rule shells enforce
  `set -euo pipefail`, rule-scoped stale-output clearing (including guarded
  directory clears for the STAR index and varlociraptor testcase outputs and
  declared `.bai` validation for `apply_bqsr_consensus`), `mktemp` scratch
  isolation with function-form EXIT cleanup (`cleanup() { ...; }` +
  `trap cleanup EXIT`, accepted by v0.35.0 and v0.38.1; v0.35.0's
  recursive-deletion check rejects only the shell-escaped `'\''` form of a
  single-quoted trap inside its conda wrapper, while accepting the raw form),
  and fail-closed output validation/staging;
  `test/check_gated_hardening.py`, `test/test_gated_hardening_contracts.py`
  and `test/test_gated_shells.py` guard and execute that contract.

## Test

```bash
bash test/run.sh
# or point at another engine binary:
OXO=/path/to/oxo-flow bash test/run.sh
```

The acceptance suite runs `oxo-flow validate`, `lint`, `dry-run`, `debug`, and
offline checks: sample/group parameterization (default paths preserved and a
full override using a new sample id/group/alias/platform/purity plus every
gated branch), delly pinned download/local copy, pangenome autoindex memory
and gate, datavzrd spells-path rewiring, clean-tree plan reproducibility
(89/89 default rules), branch planning for every gated config key, plus the
static contract and executed-shell tests in `test/check_gated_hardening.py`,
`test/test_gated_hardening_contracts.py`, `test/test_gated_shells.py`,
`test/check_audit_contracts.py`, `test/test_audit_contracts.py`,
`test/test_audit_fixes.py`, `test/test_population_annotation.py` and the
rendered-shell checks. Tests that
need optional tools (vembrane, pandas/pysam, R) skip with a message when the
tool is unavailable; CI pins oxo-flow v0.35.0 and probes the minimum v0.17.0. The suite runs in temporary
directories and never deletes a pre-existing `results/` or reference files.

## Source and license

Upstream: **[snakemake-workflows/dna-seq-varlociraptor](https://github.com/snakemake-workflows/dna-seq-varlociraptor)** @ `v6.13.1` (commit `42164f27228d23c8abfbce0d64c784666e82e385`), MIT license. See [NOTICE.md](NOTICE.md) for attribution and [LICENSE.upstream](LICENSE.upstream) for the upstream license text.

Apache-2.0. Copyright (c) 2026 oxo-flow-community.
