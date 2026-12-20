#!/usr/bin/env python3
"""Mutation self-checks for test/check_audit_contracts.py.

Copies the contract-relevant files into a temporary root, confirms the
unmutated tree passes, then reverts each G4 audit fix one at a time and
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


def mutation(relpath, old, new, expect, root):
    path = root / relpath
    if not path.exists():
        return "missing file " + relpath
    original = path.read_text()
    if old not in original:
        return f"mutation anchor missing in {relpath}: {old[:60]}"
    path.write_text(original.replace(old, new, 1))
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
             '(set -euo pipefail\nif [ -n "{config.target_regions}" ]; then',
             '(if [ -n "{config.target_regions}" ]; then',
             "set -euo pipefail", "filter_group_regions"),
            ("modules/maf.oxoflow", "set -euo pipefail\nvcf2maf.pl", "vcf2maf.pl",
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
        ]
        for rel, old, new, expect, label in cases:
            problem = mutation(rel, old, new, expect, tmp)
            if problem:
                print(f"mutation self-check failed ({label}): {problem}")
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

    print(f"  mutation self-checks caught all {len(cases) + 1} reverted audit fixes")
    return 0


if __name__ == "__main__":
    sys.exit(main())
