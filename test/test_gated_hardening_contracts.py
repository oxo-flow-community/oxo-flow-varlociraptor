#!/usr/bin/env python3
"""Mutation self-checks for test/check_gated_hardening.py.

Copies modules/ into a temporary checkout, verifies the baseline passes, then
reverts one hardening guard at a time and requires the checker to fail with a
diagnostic naming that guard.  This proves the static contract is not a
vacuous string-format check.
"""
import pathlib
import shutil
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
CHECKER = ROOT / "test" / "check_gated_hardening.py"


def run_checker(root):
    return subprocess.run(
        [sys.executable, "-I", str(CHECKER), "--root", str(root)],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        universal_newlines=True,
    )


def mutate(root, relpath, old, new, expect, occurrence=1):
    path = root / relpath
    if not path.exists():
        return f"missing {relpath}"
    original = path.read_text()
    start = 0
    idx = -1
    for _ in range(occurrence):
        idx = original.find(old, start)
        if idx < 0:
            return f"anchor missing in {relpath} (occurrence {occurrence}): {old[:70]!r}"
        start = idx + len(old)
    path.write_text(original[:idx] + new + original[idx + len(old):])
    try:
        proc = run_checker(root)
        if proc.returncode == 0:
            return f"mutation in {relpath} was NOT caught"
        if expect not in proc.stdout:
            return (
                f"mutation in {relpath} caught without expected {expect!r}: "
                f"{proc.stdout[:400]}"
            )
    finally:
        path.write_text(original)
    return None


GUARD_BLOCK_POP = (
    'ins=({input[0]} {input[2]})\n'
    'for o in "${outs[@]}"; do\n'
    '  for i in "${ins[@]}"; do\n'
    '    [ "$o" != "$i" ] || { echo "refusing to overwrite input: $i" >&2; exit 1; }\n'
    '  done\n'
    'done'
)

CASES = [
    (
        "modules/table.oxoflow",
        "set -euo pipefail\nouts=({output})\nins=({input[0]} {input[1]})",
        "outs=({output})\nins=({input[0]} {input[1]})",
        "missing set -euo pipefail",
        1,
        "strict mode removed (vembrane_table)",
    ),
    (
        "modules/population.oxoflow",
        GUARD_BLOCK_POP,
        "ins=({input[0]} {input[2]})",
        "missing input/output collision guard",
        1,
        "output/input collision guard removed (population_db_update)",
    ),
    (
        "modules/population.oxoflow",
        'rm -f {output}\ntmpdir=$(mktemp -d "${TMPDIR:-/tmp}/oxo-pop-clean-db-XXXXXX")',
        'tmpdir=$(mktemp -d "${TMPDIR:-/tmp}/oxo-pop-clean-db-XXXXXX")',
        "stale output clearing",
        1,
        "stale output clearing removed (clean_population_db)",
    ),
    (
        "modules/qc.oxoflow",
        'tmpdir=$(mktemp -d "${TMPDIR:-/tmp}/oxo-qc-somalier-find-sites-XXXXXX")',
        "tmpdir=$(mktemp -d)",
        "mktemp",
        1,
        "scratch moved back to shared /tmp (somalier_find_sites)",
    ),
    (
        "modules/qc.oxoflow",
        "cleanup() { rm -rf \"$tmpdir\"; }\ntrap cleanup EXIT\nout_tmp=\"$tmpdir/sites.vcf.gz\"",
        'out_tmp="$tmpdir/sites.vcf.gz"',
        "EXIT trap cleaning $tmpdir",
        1,
        "scratch cleanup trap removed (somalier_find_sites)",
    ),
    (
        "modules/table.oxoflow",
        '[ "$(head -c 4 "$out_tmp")" = "PAR1" ]',
        "true",
        "PAR1",
        1,
        "parquet magic validation removed (vembrane_table)",
    ),
    (
        "modules/maf.oxoflow",
        "grep -q '^##fileformat=VCF' \"$out_tmp\"",
        "true",
        "VCF header validation",
        1,
        "VCF header validation removed (group_bcf_to_vcf_variants)",
    ),
    (
        "modules/fusion.oxoflow",
        "TMPDIR=\"$tmpdir\" bcftools index -f -o \"$idx_tmp\" {input}",
        "TMPDIR=\"$tmpdir\" bcftools index -f {input}",
        "staged index via -o",
        1,
        "bcftools index write-in-place restored (bcf_index_arriba_candidates)",
    ),
    (
        "modules/fusion.oxoflow",
        'if ! arriba_help=$(arriba -h 2>&1); then\n'
        '  echo "arriba -h failed" >&2\n'
        '  exit 1\n'
        'fi\n',
        "arriba_help=$(arriba -h 2>&1 || true)\n",
        "arriba help probe",
        1,
        "masked arriba help probe restored",
    ),
    (
        "modules/fusion.oxoflow",
        'test -s resources/star_genome/Genome || { echo "STAR genomeGenerate produced no Genome file" >&2; exit 1; }\n',
        "",
        "STAR genome output",
        1,
        "STAR output validation removed before marker touch",
    ),
    (
        "modules/primers.oxoflow",
        'samtools sort -n -T "$tmpdir/sort" {input}',
        "samtools sort -n {input}",
        "primer_to_bed must isolate",
        1,
        "samtools sort scratch -T removed (primer_to_bed)",
    ),
    (
        "modules/calling.oxoflow",
        '--alignment-properties {input[5]} {input[0]} --bam {input[3]} --output "$out_tmp"',
        "--alignment-properties {input[5]} {input[0]} --bam {input[3]} --output {output}",
        "varlociraptor preprocess must stage",
        1,
        "preprocess staging removed (freebayes)",
    ),
    (
        "modules/testcase.oxoflow",
        'test -n "$(find "$testcase_dir" -mindepth 1 ! -name .completed -print -quit)"',
        "true",
        "testcase marker must be backed",
        1,
        "testcase non-marker output check removed",
    ),
    (
        "modules/testcase.oxoflow",
        'rm -rf "$testcase_dir"\nmkdir -p "$testcase_dir"',
        'mkdir -p "$testcase_dir"',
        "testcase output directory is not cleared",
        1,
        "testcase stale directory clearing removed",
    ),
    (
        "modules/testcase.oxoflow",
        "for f in testcase.yaml candidates.vcf ref.fa scenario.yaml {config.sample_alias}.bam; do",
        "for f in ; do",
        "testcase expected per-locus output files",
        1,
        "testcase expected output file validation removed",
    ),
    (
        "modules/fusion.oxoflow",
        'rm -rf "$star_dir"\nmkdir -p "$star_dir"',
        'mkdir -p "$star_dir"',
        "star_index must clear",
        1,
        "star_index stale genome directory clearing removed",
    ),
    (
        "modules/fusion.oxoflow",
        "for f in SA SAindex genomeParameters.txt; do",
        "for f in Genome; do",
        "star_index must validate",
        1,
        "star_index required index file validation removed",
    ),
    (
        "modules/consensus.oxoflow",
        'if ! test -s {output[0]} || ! test -s {output[1]}; then\n'
        '  rm -f {output[0]} {output[1]}\n'
        '  echo "GATK ApplyBQSR produced incomplete outputs (non-empty BAM and .bai required)" >&2\n'
        '  exit 1\n'
        'fi\n'
        'test -s {output[0]}\n'
        'test -s {output[1]}',
        "test -s {output[0]}",
        "apply_bqsr_consensus must validate",
        1,
        "apply_bqsr_consensus .bai validation removed",
    ),
    (
        "modules/mapping_bwa.oxoflow",
        'if ! TMPDIR="$tmpdir" bwa index -p resources/genome.dna.homo_sapiens.GRCh38.111.fasta {input}; then\n'
        '  rm -f {output[0]} {output[1]} {output[2]} {output[3]} {output[4]}\n'
        '  echo "bwa index failed; removed partial outputs" >&2\n'
        '  exit 1\n'
        'fi\n',
        "TMPDIR=\"$tmpdir\" bwa index -p resources/genome.dna.homo_sapiens.GRCh38.111.fasta {input}\n",
        "bwa_index must clean partial outputs",
        1,
        "bwa_index partial-output cleanup removed",
    ),
]


def main():
    with tempfile.TemporaryDirectory(prefix="gated-hardening-") as tmp_name:
        tmp = pathlib.Path(tmp_name)
        shutil.copytree(str(ROOT / "modules"), str(tmp / "modules"))
        base = run_checker(tmp)
        if base.returncode != 0:
            print("mutation self-check: baseline checker failed:")
            print(base.stdout)
            return 1
        for rel, old, new, expect, occurrence, label in CASES:
            problem = mutate(tmp, rel, old, new, expect, occurrence)
            if problem:
                print(f"mutation self-check failed ({label}): {problem}")
                return 1
    print(
        f"  gated hardening mutation self-checks caught all {len(CASES)} "
        "reverted guards"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
