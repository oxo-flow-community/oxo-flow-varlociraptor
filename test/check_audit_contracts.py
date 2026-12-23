#!/usr/bin/env python3
"""Offline static contracts for the varlociraptor port fixes.

Verifies that the verified fixes cannot silently regress: annotation filter
symbols, table/MAF fields and ordering, report sorting and declared variables
inputs, branch target reachability, RNA STAR routing, primer index/path and
paired/single contracts, fail-closed shells and downloads, CADD URL selection,
exact environment closures, and documentation/config drift.  Supports --root
for mutation self-tests (test/test_audit_contracts.py).
"""

import argparse
import json
import pathlib
import re
import sys

try:
    import tomllib
except ModuleNotFoundError:  # pragma: no cover - Python < 3.11
    tomllib = None

SHELL_RE = re.compile(
    r'(?ms)^shell\s*=\s*(?:"""(.*?)"""|\'\'\'(.*?)\'\'\'|"((?:\\.|[^"\\])*)")\s*(?=\n)'
)


def load_rules(root):
    rules = {}
    for path in sorted((root / "modules").glob("*.oxoflow")):
        text = path.read_text()
        for block in re.split(r"(?m)^\[\[rules\]\]\s*$", text)[1:]:
            name = re.search(r'(?m)^name\s*=\s*"([^"]+)"', block)
            if not name:
                continue
            rules[name.group(1)] = (path.name, block)
    return rules


def parsed_shells(root):
    """Engine-equivalent shell strings after TOML unescaping."""
    parsed = {}
    if tomllib is None:
        return parsed
    for path in sorted((root / "modules").glob("*.oxoflow")):
        data = tomllib.loads(path.read_text())
        for rule in data.get("rules", []):
            parsed[rule["name"]] = rule.get("shell", "")
    return parsed


def shell_of(block):
    m = SHELL_RE.search(block)
    if not m:
        return ""
    return next(g for g in m.groups() if g is not None)


def field(block, name):
    m = re.search(r'(?m)^' + re.escape(name) + r'\s*=\s*(.+)$', block)
    return m.group(1).strip().replace('\\"', '"') if m else ""


def clean_shell(shell):
    return re.sub(r"(?m)^\s*#.*$", "", shell)


def iter_rule_infos(root):
    """Return [{'file', 'name', 'shell', 'conda'}] for every rule in main/modules.

    Works both with tomllib (Python >= 3.11) and without it so the contract
    also holds when `python3 -I test/check_audit_contracts.py` runs on 3.9/3.10.
    """
    infos = []
    paths = [root / "main.oxoflow"] + sorted((root / "modules").glob("*.oxoflow"))
    for path in paths:
        if not path.exists():
            continue
        text = path.read_text()
        if tomllib is not None:
            for rule in tomllib.loads(text).get("rules", []):
                env = rule.get("environment") or {}
                conda = env.get("conda", "") if isinstance(env, dict) else ""
                infos.append({
                    "file": path.name,
                    "name": rule.get("name", ""),
                    "shell": rule.get("shell", ""),
                    "conda": conda or "",
                })
            continue
        header_re = re.compile(r"^\[(rules(?:\.[A-Za-z0-9_]+)?|[A-Za-z_][A-Za-z0-9_.-]*)\]\s*$")
        for chunk in re.split(r"(?m)^\[\[rules\]\]\s*$", text)[1:]:
            kept = []
            for line in chunk.splitlines():
                m = header_re.match(line)
                if m and m.group(1) != "rules" and not m.group(1).startswith("rules."):
                    break
                kept.append(line)
            block = "\n".join(kept)
            name = field(block, "name").strip('"')
            conda = ""
            in_env = False
            for line in block.splitlines():
                s = line.strip()
                if s.startswith("["):
                    in_env = (s == "[rules.environment]")
                    continue
                if in_env:
                    cm = re.match(r'^conda\s*=\s*"([^"]*)"', s)
                    if cm:
                        conda = cm.group(1)
                        break
            infos.append({
                "file": path.name,
                "name": name,
                "shell": shell_of(block),
                "conda": conda,
            })
    return infos


def env_dependency_pins(spec_path):
    """Map top-level conda dependency name -> pinned version (None if unpinned)."""
    pins = {}
    if not spec_path.is_file():
        return pins
    in_deps = False
    dep_indent = None
    for raw in spec_path.read_text().splitlines():
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        if not raw[0].isspace():
            in_deps = raw.split(":", 1)[0].strip() == "dependencies"
            dep_indent = None
            continue
        if not in_deps:
            continue
        indent = len(raw) - len(raw.lstrip())
        item = raw.strip()
        if item == "pip:" or not item.startswith("- "):
            continue
        if dep_indent is None:
            dep_indent = indent
        elif indent != dep_indent:
            continue
        m = re.match(
            r"^(?:[A-Za-z0-9_.-]+::)?([A-Za-z0-9_.-]+)\s*(?:==|=)?([^=\s#]+)?",
            item[2:].strip(),
        )
        if m:
            ver = m.group(2)
            # Bare names with no '=' must record None (unpinned), not name text.
            if "=" not in item:
                ver = None
            pins[m.group(1).lower()] = ver
    return pins


def logical_commands(shell):
    flat = re.sub(r"\\\s*\n\s*", " ", clean_shell(shell))
    return [line.strip() for line in flat.splitlines() if line.strip()]


def check(root):
    errors = []
    rules = load_rules(root)

    def err(msg):
        errors.append(msg)

    def require_rule(name):
        if name not in rules:
            err(f"missing rule: {name}")
            return ("", "")
        return rules[name]

    # 1. Annotation filter: gene list symbols match ANN['SYMBOL'].
    genes_path = root / "config" / "super_interesting_genes.tsv"
    genes = [g.strip() for g in genes_path.read_text().splitlines() if g.strip()]
    if set(genes) != {"MSH6", "DDB2"}:
        err(f"super_interesting_genes.tsv must contain symbols MSH6/DDB2, got {genes}")
    if any(g.startswith("ENSG") for g in genes):
        err("super_interesting_genes.tsv still contains Ensembl gene IDs")
    _, block = require_rule("filter_by_annotation")
    sh = shell_of(block)
    if "ANN['SYMBOL'] in AUX['super_interesting_genes']" not in sh:
        err("filter_by_annotation must filter ANN['SYMBOL'] against the aux list")
    if "'HIGH' in ANN['IMPACT']" not in sh:
        err("filter_by_annotation must retain the HIGH impact filter")

    # 2. Variant table header/expression align and include SWISSPROT.
    _, block = require_rule("vembrane_table")
    sh = shell_of(block)
    m = re.search(
        r'--header\s+\\\s*\n\s*"([^"]+)"\s+\\\s*\n\s*"([^"]+)"', sh
    )
    if not m:
        err("vembrane_table: could not parse header/expression lists")
    else:
        header = [c.strip() for c in m.group(1).split(",")]
        exprs = [c.strip() for c in m.group(2).split(",")]
        if len(header) != 35 or len(exprs) != 35:
            err(f"vembrane_table: expected 35 columns, got {len(header)}/{len(exprs)}")
        if len(header) != len(exprs):
            err("vembrane_table: header and expression counts differ")
        if "swissprot" not in header or "ANN['SWISSPROT']" not in exprs:
            err("vembrane_table: missing SWISSPROT column/expression")
        else:
            idx = header.index("swissprot")
            if exprs[idx] != "ANN['SWISSPROT']":
                err("vembrane_table: swissprot column is not mapped to ANN['SWISSPROT']")
            if idx + 1 >= len(header) or header[idx + 1] != "end position":
                err("vembrane_table: swissprot must precede end position")
        if "max population frequency" not in header or "ANN['MAX_AF']" not in exprs:
            err("vembrane_table: MAX_AF/max population frequency mapping missing")
        if "gnomADg_AF" in sh:
            err("vembrane_table: stale gnomADg_AF field remains")

    # 3. Report sorting and variables.json inputs.
    _, block = require_rule("process_call_tables")
    sh = shell_of(block)
    m = re.search(r"--sorting '([^']+)'", sh)
    if not m:
        err("process_call_tables: --sorting argument missing")
    else:
        try:
            sorting = json.loads(m.group(1))
        except json.JSONDecodeError as exc:
            err(f"process_call_tables: invalid sorting JSON: {exc}")
            sorting = None
        if sorting != ["binned max vaf", "impact", "revel"]:
            err(f"process_call_tables: sorting must be upstream default, got {sorting}")
    for name in ("datavzrd_variants_calls", "datavzrd_coverage", "datavzrd_fusion_calls"):
        _, block = require_rule(name)
        variables = re.search(r"(resources/datavzrd/[A-Za-z0-9_.-]+\.variables\.json)", shell_of(block))
        if not variables:
            err(f"{name}: variables.json path missing from shell")
        elif variables.group(1) not in block:
            err(f"{name}: referenced {variables.group(1)} not declared as input")
        elif field(block, "input").find(variables.group(1)) < 0 and variables.group(1) not in block.split("shell")[0]:
            err(f"{name}: referenced {variables.group(1)} not declared as input")

    # 4. MAF fields and calling-type gating.
    for name in ("group_vcf_to_maf_variants", "group_vcf_to_maf_fusions"):
        _, block = require_rule(name)
        sh = shell_of(block)
        if "MAX_AF" not in sh or "gnomADg_AF" in sh:
            err(f"{name}: retain-ann must use MAX_AF, not gnomADg_AF")
        if 'config.calling' not in field(block, "when"):
            err(f"{name}: must gate on config.calling")
        if "target = true" not in block:
            err(f"{name}: terminal MAF rule must be target=true")

    # 5. Branch targets must make gated modules reachable in no-`-t` plans.
    for name in (
        "get_sra", "fastp_pipe", "fastp_se", "fastp_pe",
        "trim_primers", "population_db_update", "download_cadd_scores_for_vep",
        "estimate_mutational_burden_curve", "estimate_mutational_burden_hist",
        "plot_mutational_signatures", "map_reads_bwa",
        "chm_eval_sample", "chm_to_fastq", "chm_eval_kit", "chromosome_map",
        "multiqc", "plot_putative_sample_swaps",
        "testcase_freebayes", "testcase_delly",
        "datavzrd_variants_calls", "datavzrd_coverage", "datavzrd_fusion_calls",
    ):
        _, block = require_rule(name)
        if "target = true" not in block:
            err(f"{name}: missing target=true (branch unreachable from no-`-t` plan)")

    # 6. RNA datatype routes to STAR, not vg giraffe.
    _, block = require_rule("map_reads_vg")
    if 'datatype != \\"rna\\"' not in field(block, "when") and "datatype != \"rna\"" not in field(block, "when"):
        err("map_reads_vg: must be gated off for datatype=rna")
    for name in ("star_index", "star_align"):
        _, block = require_rule(name)
        when = field(block, "when")
        if 'datatype == \\"rna\\"' not in when and 'datatype == "rna"' not in when:
            err(f"{name}: must run for datatype=rna (and fusion_activate)")
        if "fusion_activate" not in when:
            err(f"{name}: must stay available for fusion_activate")
    for name in (
        "sort_alignments_star", "bam_index_sorted_star", "annotate_umis_star",
        "mark_duplicates_star", "mark_duplicates_umi_star",
    ):
        _, block = require_rule(name)
        if "datatype" not in field(block, "when") or "rna" not in field(block, "when"):
            err(f"{name}: missing datatype=rna gate")
    for name in ("mark_duplicates", "mark_duplicates_umi", "annotate_umis"):
        _, block = require_rule(name)
        if "datatype != \"rna\"" not in field(block, "when") and 'datatype != \\"rna\\"' not in field(block, "when"):
            err(f"{name}: default rule must be gated off for datatype=rna")
    _, block = require_rule("star_index")
    if "genomeSAindexNbases 2" in shell_of(block) or "genomeSAindexNbases" in shell_of(block):
        err("star_index: must not set genomeSAindexNbases 2 for human genome")

    # 6b. bwa activation must replace vg giraffe for DNA and feed dedup.
    for name in ("map_reads_vg", "sort_alignments", "mark_duplicates", "mark_duplicates_umi", "annotate_umis"):
        _, block = require_rule(name)
        if "!config.bwa_align_activate" not in field(block, "when"):
            err(f"{name}: must be gated off when bwa_align_activate is on")
    for name, gate in (
        ("sort_alignments_bwa", "bwa_align_activate"),
        ("mark_duplicates_bwa", "bwa_align_activate"),
        ("mark_duplicates_umi_bwa", "bwa_align_activate"),
    ):
        _, block = require_rule(name)
        if gate not in field(block, "when") or "datatype" not in field(block, "when"):
            err(f"{name}: missing bwa/DNA gate")
        if "results/mapped/bwa/{config.sample_id}" not in block:
            err(f"{name}: must consume the bwa-mapped BAM")
    for name in ("bam_index_sorted_bwa", "annotate_umis_bwa"):
        _, block = require_rule(name)
        if "bwa_align_activate" not in field(block, "when") or "umi_read" not in field(block, "when"):
            err(f"{name}: missing bwa/UMI gate")
    _, bwa = require_rule("map_reads_bwa")
    if 'datatype != \"rna\"' not in field(bwa, "when") and 'datatype != "rna"' not in field(bwa, "when"):
        err("map_reads_bwa: must not run for datatype=rna (STAR takes priority)")

    _, cons_default = require_rule("calc_consensus_reads")
    _, cons_primers = require_rule("calc_consensus_reads_primers")
    if "!config.primers_activate" not in field(cons_default, "when"):
        err("calc_consensus_reads: default rule must be gated off when primers_activate")
    if "config.primers_activate" not in field(cons_primers, "when") or "results/trimmed/{config.sample_id}.trimmed.bam" not in cons_primers:
        err("calc_consensus_reads_primers: missing primer-trimmed input twin")

    # 6c. Engine-TOML-rendered bwa read groups must use escaped \\t, never TAB.
    parsed = parsed_shells(root)
    for name in (
        "map_reads_bwa", "map_primers", "map_primers_paired",
        "map_consensus_reads_pe", "map_consensus_reads_se",
    ):
        shell = parsed.get(name, "")
        if not shell:
            err(f"{name}: parsed shell missing (tomllib unavailable?)")
            continue
        if "\t" in shell:
            err(f"{name}: TOML-rendered shell contains a literal TAB in bwa -R read group")
        if "@RG\\tID:" not in shell:
            err(f"{name}: TOML-rendered shell lacks escaped @RG\\tID read-group prefix")
    # Arriba version probe must match only a numeric Version: line.
    arriba_shell = parsed.get("arriba", "")
    if "awk '/^Version: / { print $2; exit }'" not in arriba_shell:
        err("arriba: version probe must match only ^Version: and print the numeric field")
    if "/Arriba |^Version:" in arriba_shell:
        err("arriba: version probe still matches the banner line")
    if "grep -Eq '^[0-9]+(\\.[0-9]+)+$'" not in arriba_shell:
        err("arriba: version probe lacks numeric validation")
    if "printf '%s\\n'" not in arriba_shell:
        err("arriba: printf newline is not TOML-escaped (rendered as a real newline)")

    # 7. Primer/bwa contract: .fasta index names, paired/single orientation,
    #    trimmed BAM wired into BQSR, consensus bwa gate and prefix.
    _, bwa_block = require_rule("bwa_index")
    for ext in ("amb", "ann", "bwt", "pac", "sa"):
        if f"GRCh38.111.fasta.{ext}" not in bwa_block:
            err(f"bwa_index: missing .fasta.{ext} output")
    if "config.consensus_activate" not in field(bwa_block, "when"):
        err("bwa_index: gate must include consensus_activate")
    if "bwa index -p resources/genome.dna.homo_sapiens.GRCh38.111.fasta " not in shell_of(bwa_block):
        err("bwa_index: command prefix must include .fasta")
    for name in ("map_primers", "map_primers_paired"):
        _, block = require_rule(name)
        for ext in ("amb", "ann", "bwt", "pac", "sa"):
            if f"GRCh38.111.fasta.{ext}" not in block:
                err(f"{name}: missing .fasta.{ext} index input")
        if "GRCh38.111.fasta " not in shell_of(block):
            err(f"{name}: bwa mem reference prefix must include .fasta")
    _, single_map = require_rule("map_primers")
    _, paired_map = require_rule("map_primers_paired")
    if "config.primers_fa2 == \"\"" not in field(single_map, "when"):
        err("map_primers: must gate on empty primers_fa2")
    if "config.primers_fa2 != \"\"" not in field(paired_map, "when") or "{config.primers_fa2}" not in paired_map:
        err("map_primers_paired: must gate/input on non-empty primers_fa2")
    _, filter_single = require_rule("filter_unmapped_primers")
    _, filter_paired = require_rule("filter_unmapped_primers_paired")
    if "-F 4" not in shell_of(filter_single) or "-F 12" not in shell_of(filter_paired):
        err("filter_unmapped_primers: single must use -F 4 and paired -F 12")
    _, bed_single = require_rule("primer_to_bed")
    _, bed_paired = require_rule("primer_to_bed_paired")
    if "uniform_primers.bed" not in field(bed_single, "output") or "-bedpe" in shell_of(bed_single):
        err("primer_to_bed: single branch must emit .bed without -bedpe")
    if "uniform_primers.bedpe" not in field(bed_paired, "output") or "-bedpe" not in shell_of(bed_paired):
        err("primer_to_bed_paired: paired branch must emit .bedpe with -bedpe")
    _, build_single = require_rule("build_primer_regions")
    _, build_paired = require_rule("build_primer_regions_paired")
    if "uniform_primers.bed" not in field(build_single, "input") or "uniform_primers.bedpe" not in field(build_paired, "input"):
        err("build_primer_regions: single/paired inputs must be .bed/.bedpe")
    _, trim = require_rule("trim_primers")
    trim_sh = shell_of(trim)
    if "config.primers_fa2" not in trim_sh or "--first-of-pair" not in trim_sh:
        err("trim_primers: must branch --first-of-pair on primers_fa2")
    if "if [ -z \"{config.primers_fa2}\" ]" not in trim_sh:
        err("trim_primers: missing explicit primers_fa2 conditional")
    for name in ("recalibrate_base_qualities_primers", "apply_bqsr_primers"):
        _, block = require_rule(name)
        if "config.primers_activate" not in field(block, "when"):
            err(f"{name}: missing primers_activate gate")
        if "results/trimmed/{config.sample_id}.trimmed.bam" not in block:
            err(f"{name}: must consume the primer-trimmed BAM")
    for name in ("recalibrate_base_qualities", "apply_bqsr"):
        _, block = require_rule(name)
        if "!config.primers_activate" not in field(block, "when"):
            err(f"{name}: default twin must be gated off when primers_activate")
    _, idx_trim = require_rule("bam_index_trimmed")
    if "results/trimmed/{config.sample_id}.trimmed.bai" not in field(idx_trim, "output"):
        err("bam_index_trimmed: missing trimmed BAI output")
    consensus_text = (root / "modules" / "consensus.oxoflow").read_text()
    if re.search(r"GRCh38\.111\.(amb|ann|bwt|pac|sa)", consensus_text):
        err("consensus.oxoflow: bwa index inputs missing .fasta")
    if "GRCh38.111.fasta {input[0]}" not in consensus_text:
        err("consensus.oxoflow: bwa mem prefix missing .fasta")

    # 8. Fail-closed shells and downloads.
    strict_needed = [
        "filter_group_regions_expanded", "filter_group_regions_covered",
        "get_target_regions", "merge_expanded_group_regions", "merge_covered_group_regions",
        "download_delly_excluded_regions", "build_sample_regions",
        "map_reads_vg", "postprocess_vg_alignments", "sort_alignments", "sort_alignments_star",
        "mark_duplicates", "mark_duplicates_umi", "mark_duplicates_star",
        "mark_duplicates_umi_star", "mark_duplicates_bwa", "mark_duplicates_umi_bwa",
        "sort_alignments_bwa", "annotate_umis_bwa", "splitncigarreads",
        "recalibrate_base_qualities", "recalibrate_base_qualities_rna",
        "recalibrate_base_qualities_primers", "apply_bqsr", "apply_bqsr_rna",
        "apply_bqsr_primers", "freebayes", "delly", "filter_candidates_by_annotation_freebayes",
        "filter_candidates_by_annotation_delly", "annotate_vcfs",
        "determine_coding_regions", "calculate_covered_coding_sites",
        "estimate_mutational_burden_curve", "estimate_mutational_burden_hist",
        "download_cosmic_signatures", "process_revel_scores", "remove_iupac_codes",
        "get_reference_paths", "primer_to_bed", "primer_to_bed_paired",
        "filter_unmapped_primers", "filter_unmapped_primers_paired",
        "trim_primers", "build_primer_regions", "build_primer_regions_paired",
        "group_vcf_to_maf_variants", "group_vcf_to_maf_fusions",
        "download_cadd_scores_for_vep", "fastqc_r1", "fastqc_r2", "multiqc",
        "population_filter_variants", "prepare_oncoprint", "bedtools_merge",
        "get_sra", "fastp_pe", "fastp_se", "testcase_freebayes", "testcase_delly",
    ]
    for name in strict_needed:
        _, block = require_rule(name)
        if "set -euo pipefail" not in clean_shell(shell_of(block)):
            err(f"{name}: missing set -euo pipefail")
    for name, (module, block) in rules.items():
        sh = clean_shell(shell_of(block))
        if not sh:
            continue
        commands = logical_commands(sh)
        complex_shell = (
            len(commands) > 1
            or " | " in sh
            or "&&" in sh
            or "tmpdir=" in sh
            or "trap " in sh
        )
        if complex_shell and "set -euo pipefail" not in sh:
            err(f"{module}:{name}: multi-command/pipeline shell lacks set -euo pipefail")
    maf = rules["group_vcf_to_maf_variants"][1] + rules["group_vcf_to_maf_fusions"][1]
    if re.search(r";\s*!?\s*\(grep", maf) or re.search(r"2>\{log\};", maf):
        err("MAF: trailing '; ! (grep ...)' masking pattern remains")
    if "test -s {output}" not in shell_of(rules["group_vcf_to_maf_variants"][1]):
        err("MAF: missing fail-closed output size check")

    # Touched marker outputs must be checked for existence, not size.
    marker_checks = [
        ("testcase_freebayes", "test -f {output[0]}"),
        ("testcase_delly", "test -f {output[0]}"),
        ("chm_eval_kit", "test -f {output}"),
        ("star_index", "test -f resources/star_genome/.genome_complete"),
        ("get_vep_cache", "test -f resources/vep/cache/.cache_complete"),
        ("get_vep_plugins", "test -f resources/vep/plugins/.plugins_complete"),
        ("prepare_oncoprint", "test -f {output[1]}"),
    ]
    for name, expected in marker_checks:
        _, block = require_rule(name)
        if expected not in shell_of(block):
            err(f"{name}: touched marker checked with test -s instead of test -f ({expected})")

    # Download rules: no bare retry loops ending with sleep, no curl without -f.
    for name in (
        "get_genome", "get_known_variants", "get_vep_cache", "get_pangenome",
        "get_annotation", "download_revel", "chm_eval_sample", "chm_eval_kit",
        "download_cosmic_signatures", "download_delly_excluded_regions",
    ):
        _, block = require_rule(name)
        sh = shell_of(block)
        if "download_retry" not in sh:
            err(f"{name}: download must use scripts/download_helpers.sh download_retry")
        if re.search(r"for\s+i\s+in\s+\$\(seq 1 100\)", sh):
            err(f"{name}: raw retry loop without failure-status handling remains")
    for name, (module, block) in rules.items():
        for line in clean_shell(shell_of(block)).splitlines():
            if re.search(r"\bcurl\b", line) and "download_retry" not in line:
                if not re.search(r"\bcurl\b[^\n]*(?:\s-f\b|--fail)", line):
                    err(f"{module}:{name}: curl invocation without --fail/-f: {line.strip()[:80]}")
    _, known = require_rule("get_known_variants")
    known_sh = shell_of(known)
    if "homo_sapiens-chr*.vcf.gz" in known_sh or "homo_sapiens-chr*.vcf.gz" in field(known, "shell"):
        err("get_known_variants: lexical glob order remains")
    if "for chrom in 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X Y MT" not in known_sh:
        err("get_known_variants: explicit ordered chromosome list missing")
    if "${files[@]}" not in known_sh:
        err("get_known_variants: concat must use ordered files array")
    helper = root / "scripts" / "download_helpers.sh"
    if not helper.exists():
        err("scripts/download_helpers.sh missing")
    else:
        helper_text = helper.read_text()
        if "curl -fL -C -" not in helper_text or "return 1" not in helper_text:
            err("download_helpers.sh: must use curl -fL and fail after exhausted attempts")

    # 9. CADD URL variant type, strictness, target.
    _, cadd = require_rule("download_cadd_scores_for_vep")
    cadd_sh = shell_of(cadd)
    for token in ("case \"{config.cadd_variant_type}\"", "whole_genome_SNVs.tsv.gz",
                  "gnomad.genomes.r4.0.indel.tsv.gz", "set -euo pipefail"):
        if token not in cadd_sh:
            err(f"download_cadd_scores_for_vep: missing {token}")
    if "target = true" not in cadd:
        err("download_cadd_scores_for_vep: missing target=true")

    # 10. Exact environment closures for the pinned env files.
    pinned_envs = {
        "datavzrd": ("datavzrd", "yte", "numpy", "pandas", "polars", "python"),
        "ensembl": ("curl", "ca-certificates", "bcftools"),
        "filter_reads": ("rust-script", "rust", "cryptography", "c-compiler", "pkg-config"),
        "chm_eval_sample": ("samtools", "curl"),
        "siglasso": ("r-base", "r-devtools", "r-glmnet", "r-nnls",
                     "r-rcolorbrewer", "r-colorramps", "r-tidyverse"),
    }
    for env, direct in pinned_envs.items():
        path = root / "envs" / f"{env}.yaml"
        if not path.exists():
            err(f"envs/{env}.yaml missing")
            continue
        text = path.read_text()
        deps = text.split("dependencies:", 1)[1]
        specs = [line.strip()[2:] for line in deps.splitlines()
                 if line.strip().startswith("- ")]
        if not specs:
            err(f"envs/{env}.yaml: no dependencies")
        exact_re = re.compile(r"^(conda-forge|bioconda)::([A-Za-z0-9_.-]+)=([^=\s]+)=([^=\s]+)$")
        for spec in specs:
            if not exact_re.match(spec):
                err(f"envs/{env}.yaml: dependency is not an exact channel::name=version=build pin: {spec}")
        names = {exact_re.match(s).group(2) for s in specs if exact_re.match(s)}
        missing = set(direct) - names
        if missing:
            err(f"envs/{env}.yaml: missing direct pinned package(s) {sorted(missing)}")
    filter_rs = (root / "scripts" / "filter_primers.rs").read_text()
    if 'indexmap = "=1.8.0"' not in filter_rs or 'version = "=0.18.0"' not in filter_rs:
        err("scripts/filter_primers.rs: Cargo dependencies must be exact-pinned")

    for unused in ("jannovar", "tabix"):
        if (root / "envs" / f"{unused}.yaml").exists():
            err(f"envs/{unused}.yaml is unused and should be removed")
    referenced = set()
    for path in (root / "modules").glob("*.oxoflow"):
        referenced.update(re.findall(r'conda\s*=\s*"envs/([^"/]+)\.yaml"', path.read_text()))
    for path in (root / "envs").glob("*.yaml"):
        if path.stem not in referenced:
            err(f"envs/{path.name} is not referenced by any rule")

    # 10b. Python interpreter environments: no rule may depend on an implicit
    # host python3/python (live failure: calling::render_scenario ran under
    # host python3 lacking PyYAML). Every rule invoking python/python3 must
    # declare a conda env that pins python, and render_scenario's env must
    # also pin pyyaml.
    py_invoke_re = re.compile(r"(?<![\w./-])python3?(?![\w./-])")
    infos = iter_rule_infos(root)
    py_env_rules = 0
    seen_names = set()
    for info in infos:
        seen_names.add(info["name"])
        shell_lines = [
            line.split("#", 1)[0] for line in clean_shell(info["shell"]).splitlines()
        ]
        if not any(py_invoke_re.search(line) for line in shell_lines):
            continue
        py_env_rules += 1
        label = f"{info['file']}:{info['name']}"
        conda = info["conda"]
        if not conda:
            err(f"{label}: shell invokes python/python3 but declares no conda environment")
            continue
        spec_path = root / conda
        if not conda.startswith("envs/") or not spec_path.is_file():
            err(f"{label}: conda environment {conda!r} is missing or outside envs/")
            continue
        pins = env_dependency_pins(spec_path)
        if not pins.get("python"):
            err(
                f"{label}: conda env {conda} must pin python=<version> "
                f"(pin {pins.get('python')!r})"
            )
        if info["name"] == "render_scenario" and not pins.get("pyyaml"):
            err(
                f"render_scenario: conda env {conda} must pin pyyaml=<version> "
                f"for scenario validation (pin {pins.get('pyyaml')!r})"
            )
    for required_py_rule in ("render_scenario", "validate_metadata"):
        if required_py_rule not in seen_names:
            err(f"python environment guard: expected rule {required_py_rule} missing")
    if py_env_rules == 0:
        err("python environment guard matched zero python-invoking rules (parser broken?)")

    # 11. Stale docstrings / thread literals / helper script.
    ctx_script = (root / "scripts" / "create_mutational_context.py").read_text()
    if "sys.exit(main())" not in ctx_script or "raise ContextError" not in ctx_script:
        err("create_mutational_context.py must fail closed (raise ContextError + sys.exit(main()))")
    if re.search(r"(?m)^\s*exit\s*\(", ctx_script):
        err("create_mutational_context.py still contains bare exit()")
    transform = (root / "scripts" / "transform_gene_regions.py").read_text()
    if "0-based" not in transform or "1-based as in the upstream script" in transform:
        err("transform_gene_regions.py docstring still claims 1-based coordinates")
    _, map_vg = require_rule("map_reads_vg")
    map_sh = shell_of(map_vg)
    for bad in ("-t 64", "--threads 63"):
        if bad in map_sh:
            err(f"map_reads_vg: thread literal {bad} exceeds declared 24 resources")
    for good in ("-t 24", "--threads 23"):
        if good not in map_sh:
            err(f"map_reads_vg: missing aligned thread flag {good}")
    _, fb = require_rule("freebayes")
    fb_sh = shell_of(fb)
    if " 96 " in fb_sh or "--threads 95" in fb_sh:
        err("freebayes: thread literal exceeds declared 24 resources")
    if ") 24 " not in fb_sh and ") 24 \\" not in fb_sh or "--threads 23" not in fb_sh:
        err("freebayes: expected 24-way parallel / 23 bcftools threads")
    _, auto = require_rule("pangenome_autoindex")
    if "--threads 64" in shell_of(auto) or "--threads 24" not in shell_of(auto):
        err("pangenome_autoindex: shell --threads must match declared 24")

    # Primer fixtures and engine-rendered shell checks must be present.
    for fixture in ("primers_fa1.fa", "primers_fa2.fa"):
        path = root / "test" / "fixtures" / fixture
        if not path.exists() or path.stat().st_size == 0:
            err(f"missing or empty primer fixture test/fixtures/{fixture}")
    run_sh = (root / "test" / "run.sh").read_text()
    for token in (
        "test/fixtures/primers_fa1.fa",
        "test/fixtures/primers_fa2.fa",
        "test/check_rendered_shells.py",
    ):
        if token not in run_sh:
            err(f"test/run.sh: missing required primer/rendered-shell assertion {token}")

    # 11b. Clean-tree reproducibility: no optional="any" rule may skip its
    # planned inputs (engine 0.38 reports them as `optional inputs missing` on
    # a clean tree); conditional target_regions and population-db inputs are
    # modeled as exclusive when-gated twins on shared outputs.
    for path in [root / "main.oxoflow", *sorted((root / "modules").glob("*.oxoflow"))]:
        if path.exists() and 'optional = "any"' in path.read_text():
            err(f"{path.name}: optional=\"any\" remains (clean-tree dry-run skips planned inputs)")
    _, pc = require_rule("process_call_tables")
    if "!config.population_db_activate" not in field(pc, "when"):
        err("process_call_tables: default twin must gate !config.population_db_activate")
    if "--population-db" in shell_of(pc):
        err("process_call_tables: default twin must not pass --population-db")
    _, pcp = require_rule("process_call_tables_population")
    if "config.population_db_activate" not in field(pcp, "when"):
        err("process_call_tables_population: must gate config.population_db_activate")
    for token in ("results/population_db.cleaned.bcf", "results/population_db.cleaned.bcf.csi"):
        if token not in pcp:
            err(f"process_call_tables_population: input {token} missing")
    if "--population-db {input[1]}" not in shell_of(pcp):
        err("process_call_tables_population: shell must pass --population-db {input[1]}")
    if field(pcp, "output") != field(pc, "output"):
        err("process_call_tables_population: output must match the default twin")
    pct = (root / "scripts" / "process-call-tables.py").read_text()
    for token in ("class PopulationDb", "--population-db", "import pysam"):
        if token not in pct:
            err(f"process-call-tables.py: missing {token}")
    if "population-db annotation is not ported" in pct:
        err("process-call-tables.py: stale 'not ported' docstring")
    for name, gate in (
        ("filter_group_regions_expanded", "len(config.target_regions) == 0"),
        ("filter_group_regions_covered", "len(config.target_regions) == 0"),
        ("filter_group_regions_expanded_targets", "len(config.target_regions) > 0"),
        ("filter_group_regions_covered_targets", "len(config.target_regions) > 0"),
    ):
        _, block = require_rule(name)
        if gate not in field(block, "when"):
            err(f"{name}: missing gate {gate}")
        if "target_regions/target_regions.bed" in block and "targets" not in name:
            err(f"{name}: default twin must not declare the target BED input")
        if "targets" in name and "target_regions/target_regions.bed" not in block:
            err(f"{name}: target twin must declare the target BED input")
    for name, gate in (
        ("scatter_candidates_freebayes", "!config.calling_atomize && len(config.target_regions) == 0"),
        ("scatter_candidates_freebayes_atomized", "config.calling_atomize && len(config.target_regions) == 0"),
        ("scatter_candidates_freebayes_targets", "len(config.target_regions) > 0"),
        ("scatter_candidates_delly", "len(config.target_regions) == 0"),
        ("scatter_candidates_delly_targets", "len(config.target_regions) > 0"),
    ):
        _, block = require_rule(name)
        if gate not in field(block, "when"):
            err(f"{name}: missing gate {gate}")
        if "targets" in name and "filtered/{config.group_name}/{config.group_name}.bcf" not in block:
            err(f"{name}: target twin must consume the offtarget-filtered BCF")

    # 12. README/metadata documentation of the changed contracts.
    readme = (root / "README.md").read_text()
    if "34-column" in readme:
        err("README still says 34-column variant table")
    if "35-column" not in readme and "35 columns" not in readme:
        err("README does not document the 35-column variant table")
    metadata = json.loads((root / "metadata.json").read_text())
    if "34-column" in metadata.get("description", ""):
        err("metadata.json description still says 34-column")
    if metadata.get("rule_count") != 215:
        err(f"metadata.json rule_count must be 215, got {metadata.get('rule_count')}")
    for rule_name in (
        "merge_trimmed_fastqs_r1_trimmed", "mark_duplicates_star",
        "map_primers_paired", "recalibrate_base_qualities_primers",
        "process_call_tables_population", "filter_group_regions_expanded_targets",
        "filter_group_regions_covered_targets", "scatter_candidates_freebayes_targets",
        "scatter_candidates_delly_targets",
    ):
        if rule_name not in metadata.get("scope", []):
            err(f"metadata.json scope missing new rule {rule_name}")
    req_text = " ".join(
        metadata.get("installation", {}).get("requirements", [])
    )
    if "Host Python 3" in readme or "envs/python.yaml" not in readme:
        err("README must document envs/python.yaml and must not claim host Python 3 for rules")
    if "host python3 is required" in req_text.lower() or "envs/python.yaml" not in req_text:
        err("metadata.json installation requirements must point to envs/python.yaml, not host python3")

    return errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", default=str(pathlib.Path(__file__).resolve().parent.parent))
    args = parser.parse_args()
    root = pathlib.Path(args.root).resolve()
    errors = check(root)
    if errors:
        for error in errors:
            print("audit contract failure: " + error)
        return 1
    print("  audit contracts: filter/table/MAF/sorting/targets/RNA/primer/shells/downloads/envs/docs OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
