#!/usr/bin/env python3
"""Mutation self-checks for test/check_audit_contracts.py.

Copies the contract-relevant files into a temporary root, confirms the
unmutated tree passes, then reverts each contract fix one at a time and
requires the checker to fail with a relevant diagnostic.
"""

import pathlib
import shutil
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
CHECKER = ROOT / "test" / "check_audit_contracts.py"


def run_checker(root):
    return subprocess.run(
        [sys.executable, "-I", str(CHECKER), "--root", str(root)],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        universal_newlines=True,
    )


def mutation(relpath, old, new, expect, root, occurrence=1):
    path = root / relpath
    if not path.exists():
        return "missing file " + relpath
    original = path.read_text()
    start = 0
    index = -1
    for _ in range(occurrence):
        index = original.find(old, start)
        if index < 0:
            return f"mutation anchor missing in {relpath} (occurrence {occurrence}): {old[:60]}"
        start = index + len(old)
    path.write_text(original[:index] + new + original[index + len(old):])
    try:
        proc = run_checker(root)
        if proc.returncode == 0:
            return f"mutation in {relpath} was NOT caught"
        if expect not in proc.stdout:
            return f"mutation in {relpath} caught without expected {expect!r}: {proc.stdout[:200]}"
    finally:
        path.write_text(original)
    return None


def main():
    with tempfile.TemporaryDirectory(prefix="audit-contracts-") as tmp_name:
        tmp = pathlib.Path(tmp_name)
        for rel in ("modules", "config", "envs", "scripts"):
            shutil.copytree(str(ROOT / rel), str(tmp / rel))
        shutil.copytree(str(ROOT / "test" / "fixtures"), str(tmp / "test" / "fixtures"))
        shutil.copy2(str(ROOT / "test" / "run.sh"), str(tmp / "test" / "run.sh"))
        for rel in ("README.md", "metadata.json"):
            shutil.copy2(str(ROOT / rel), str(tmp / rel))
        base = run_checker(tmp)
        if base.returncode != 0:
            print("mutation self-check: baseline checker failed:")
            print(base.stdout)
            return 1

        cases = [
            ("config/super_interesting_genes.tsv", "MSH6\nDDB2\n",
             "ENSG00000116062\nENSG00000134574\n", "super_interesting_genes", "symbols"),
            ("modules/table.oxoflow", "ANN['SWISSPROT'], ", "", "SWISSPROT", "swissprot"),
            ("modules/report.oxoflow",
             '--sorting \'["binned max vaf", "impact", "revel"]\'', "--sorting '[]'",
             "sorting must be upstream default", "sorting"),
            ("modules/maf.oxoflow", "Gene,MAX_AF,HGVSc", "Gene,gnomADg_AF,HGVSc",
             "MAX_AF", "gnomADg_AF"),
            ("modules/mapping_bwa.oxoflow", "GRCh38.111.fasta.amb", "GRCh38.111.amb",
             ".fasta.amb", "bwa index"),
            ("modules/fusion.oxoflow", 'datatype == \\"rna\\" || config.fusion_activate',
             "config.fusion_activate", "datatype=rna", "star"),
            ("modules/primers.oxoflow", "target = true\n", "",
             "trim_primers", "target"),
            ("modules/regions.oxoflow",
             '(set -euo pipefail\ncat {input[0]} | grep -f',
             '(cat {input[0]} | grep -f',
             "set -euo pipefail", "filter_group_regions"),
            ("modules/regions.oxoflow",
             'description = "Restrict expanded regions to the 25 reference chromosomes"\nwhen',
             'description = "Restrict expanded regions to the 25 reference chromosomes"\noptional = "any"\nwhen',
             'optional="any" remains', "optional_any_caught"),
            ("modules/report.oxoflow",
             'when = "!config.population_db_activate"',
             'when = "true"',
             "process_call_tables: default twin must gate", "population_twin_gate"),
            ("modules/report.oxoflow",
             " --population-db {input[1]}",
             "",
             "must pass --population-db", "population_twin_flag"),
            ("modules/maf.oxoflow",
             "(set -euo pipefail\nouts=({output})\nins=({input[0]} {input[1]} {input[2]})",
             "(outs=({output})\nins=({input[0]} {input[1]} {input[2]})",
             "set -euo pipefail", "group_vcf_to_maf"),
            ("envs/datavzrd.yaml", "  - conda-forge::yte=1.9.5=pyhd8ed1ab_0\n",
             "  - conda-forge::yte\n", "exact channel::name=version=build", "datavzrd"),
            ("modules/fusion.oxoflow", "--sjdbOverhang 100 \\\n",
             "--sjdbOverhang 100 \\\n  --genomeSAindexNbases 2 \\\n",
             "genomeSAindexNbases 2", "star_index"),
            ("modules/ref.oxoflow", 'bcftools concat -Oz --naive "${files[@]}"',
             'bcftools concat -Oz --naive "$tmpdir"/homo_sapiens-chr*.vcf.gz',
             "lexical glob", "get_known_variants"),
            ("scripts/create_mutational_context.py", "sys.exit(main())", "main()",
             "sys.exit(main())", "create_mutational_context"),
            ("modules/report.oxoflow",
             '    "resources/datavzrd/variant-calls.variables.json",\n', "",
             "not declared as input", "datavzrd_variants_calls"),
            ("modules/primers.oxoflow", "GRCh38.111.fasta.amb", "GRCh38.111.amb",
             ".fasta.amb", "map_primers"),
            ("modules/mapping.oxoflow", 'when = "config.datatype != \\"rna\\" && !config.bwa_align_activate"',
             'when = "config.datatype != \\"rna\\""',
             "bwa_align_activate", "map_reads_vg"),
            ("modules/consensus.oxoflow", 'when = "config.consensus_activate && config.primers_activate"',
             'when = "config.consensus_activate"',
             "calc_consensus_reads_primers", "calc_consensus_reads_primers"),
            # Python rules must declare conda envs providing pinned python/pyyaml
            ("modules/calling.oxoflow", '\n[rules.environment]\nconda = "envs/python.yaml"\n',
             "\n", "declares no conda environment", "render_scenario_missing_env"),
            ("modules/calling.oxoflow", 'conda = "envs/python.yaml"',
             'conda = "envs/pystats.yaml"', "must pin pyyaml", "render_scenario_env_without_pyyaml"),
            ("envs/python.yaml", "  - conda-forge::pyyaml=6.0.5\n",
             "", "must pin pyyaml", "python_env_missing_pyyaml"),
            ("envs/python.yaml", "  - conda-forge::pyyaml=6.0.5\n",
             "  - conda-forge::pyyaml\n", "must pin pyyaml", "python_env_unpinned_pyyaml"),
            ("envs/python.yaml", "  - conda-forge::python=3.12.16\n",
             "", "must pin python", "python_env_missing_python"),
            ("modules/metadata.oxoflow", '\n[rules.environment]\nconda = "envs/python.yaml"\n',
             "\n", "validate_metadata", "validate_metadata_missing_env"),
            ("modules/metadata.oxoflow", 'conda = "envs/python.yaml"',
             'conda = "envs/bcftools.yaml"', "must pin python", "validate_metadata_non_python_env"),
            ("modules/ref.oxoflow", 'conda = "envs/vep_plugins.yaml"',
             'conda = "envs/bcftools.yaml"', "get_vep_plugins", "other_python_rule_env_loses_python"),
            ("README.md", "envs/python.yaml", "Host Python 3 on PATH",
             "README must document envs/python.yaml", "readme_host_python_claim"),
            ("metadata.json", "envs/python.yaml", "host python3 is required",
             "metadata.json installation requirements", "metadata_host_python_claim"),
            # TOML-rendered read-group TAB regressions for all five bwa rules
            ("modules/mapping_bwa.oxoflow", "RG=ID:{config.sample_id}", "RG=ID:{config.sample_id}", "PLACEHOLDER", "placeholder"),
        ]
        # The five bwa rules each need their own occurrence-level mutation.
        bs = "\\"
        rg_cases = [
            ("modules/mapping_bwa.oxoflow", f"bwa mem -t 8 -R '@RG{bs}{bs}tID:{{config.sample_id}}", f"bwa mem -t 8 -R '@RG{bs}tID:{{config.sample_id}}", "map_reads_bwa", 1),
            ("modules/primers.oxoflow", f"bwa mem -t 8 -R '@RG{bs}{bs}tID:uniform", f"bwa mem -t 8 -R '@RG{bs}tID:uniform", "map_primers", 1),
            ("modules/primers.oxoflow", f"bwa mem -t 8 -R '@RG{bs}{bs}tID:uniform", f"bwa mem -t 8 -R '@RG{bs}tID:uniform", "map_primers_paired", 2),
            ("modules/consensus.oxoflow", f"bwa mem -t 8 -C -R '@RG{bs}{bs}tID:{{config.sample_id}}", f"bwa mem -t 8 -C -R '@RG{bs}tID:{{config.sample_id}}", "map_consensus_reads_pe", 1),
            ("modules/consensus.oxoflow", f"bwa mem -t 8 -C -R '@RG{bs}{bs}tID:{{config.sample_id}}", f"bwa mem -t 8 -C -R '@RG{bs}tID:{{config.sample_id}}", "map_consensus_reads_se", 2),
            ("modules/fusion.oxoflow", "awk '/^Version: / { print $2; exit }'", "awk '/Arriba |^Version: / { print $NF; exit }'", "arriba", 1),
        ]
        # drop the placeholder marker case
        cases = cases[:-1]
        for rel, old, new, expect, label in cases:
            problem = mutation(rel, old, new, expect, tmp)
            if problem:
                print(f"mutation self-check failed ({label}): {problem}")
                return 1

        for rel, old, new, expect, occurrence in rg_cases:
            problem = mutation(rel, old, new, expect, tmp, occurrence=occurrence)
            if problem:
                print(f"mutation self-check failed ({expect}): {problem}")
                return 1

        # Missing primer fixtures must be caught.
        fixture = tmp / "test" / "fixtures" / "primers_fa2.fa"
        saved_fixture = fixture.read_text()
        fixture.unlink()
        missing_fix = run_checker(tmp)
        fixture.write_text(saved_fixture)
        if missing_fix.returncode == 0 or "primer fixture" not in missing_fix.stdout:
            print("mutation self-check failed: missing primer fixture not caught")
            print(missing_fix.stdout)
            return 1

        # An unused env file must be caught as well.
        unused = tmp / "envs" / "tabix.yaml"
        unused.write_text("name: tabix\nchannels:\n  - conda-forge\ndependencies:\n  - tabix=0.2\n")
        caught = run_checker(tmp)
        unused.unlink()
        if caught.returncode == 0 or "unused" not in caught.stdout:
            print("mutation self-check failed: restored unused env not caught")
            print(caught.stdout)
            return 1

    print(f"  mutation self-checks caught all {len(cases) + len(rg_cases) + 2} reverted contract fixes")
    return 0


if __name__ == "__main__":
    sys.exit(main())
