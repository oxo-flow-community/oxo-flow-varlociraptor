#!/usr/bin/env python3
"""Check the default candidate filter keeps HIGH and MODERATE impact variants.

The fixture is the upstream .test/config-default-candidate-filter/calls.vcf
(snakemake-workflows/dna-seq-varlociraptor, MIT). The expression is read from
main.oxoflow so this test follows the configured default rather than a copy.

CI installs pinned vembrane (envs/vembrane.yaml's bioconda::vembrane=2.6) and
fails on any skip line, so the filter executes on CI. On a local host without
vembrane the check skips with a message; the acceptance test still asserts
the filter expression in the expanded rule commands.
"""

import shutil
import subprocess
import sys
from pathlib import Path

try:
    import tomllib
except ModuleNotFoundError:  # Python < 3.11
    tomllib = None

ROOT = Path(__file__).resolve().parents[1]
CALLS = ROOT / "test/data/candidate-filter.vcf"
MUST_BE_KEPT = {"high_modifier", "moderate", "high_moderate"}
EXPECTED_REMOVED = {"low", "modifier", "low_modifier"}


def load_candidate_filter():
    with (ROOT / "main.oxoflow").open("rb") as handle:
        return tomllib.load(handle)["config"]["candidate_filter"]


def kept_ids(expression):
    try:
        filtered = subprocess.run(
            ["vembrane", "filter", expression, str(CALLS)],
            check=True,
            capture_output=True,
            text=True,
        )
    except subprocess.CalledProcessError as error:
        raise SystemExit(f"vembrane failed:\n{error.stderr}") from error
    return {
        line.split("\t")[2]
        for line in filtered.stdout.splitlines()
        if not line.startswith("#")
    }


def main():
    if shutil.which("vembrane") is None:
        print("skip: vembrane not on PATH; filter execution not checked")
        return 0
    if tomllib is None:
        print("skip: Python 3.11+ (tomllib) required to read main.oxoflow")
        return 0

    expression = load_candidate_filter()
    kept = kept_ids(expression)

    errors = []
    if MUST_BE_KEPT - kept:
        errors.append(
            "candidate filter drops HIGH or MODERATE variants: "
            f"{sorted(MUST_BE_KEPT - kept)}"
        )
    if EXPECTED_REMOVED & kept:
        errors.append(
            "candidate filter keeps only LOW/MODIFIER variants: "
            f"{sorted(EXPECTED_REMOVED & kept)}"
        )
    if errors:
        print("\n".join(errors), file=sys.stderr)
        return 1

    print(f"kept HIGH/MODERATE variants only: {sorted(kept)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
