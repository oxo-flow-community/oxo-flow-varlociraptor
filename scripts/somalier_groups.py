"""Write the somalier groups file (one line per sample group: its comma-joined
sample names).

Port of the upstream workflow/scripts/somalier_groups.py (MIT,
snakemake-workflows dna-seq-varlociraptor v6.11.0), adapted to argv:
  somalier_groups.py --samples '{"columns": [...], "data": [...]}' --output GROUPS.txt --log LOG
or, for the workflow rule, build/validate the samples frame from the rule's
OXO_* metadata environment variables:
  somalier_groups.py --samples-from-env --output GROUPS.txt --log LOG

Upstream writes `snakemake.params.samples.groupby("group").apply(
lambda df: ",".join(df["sample_name"]), include_groups=False).to_csv(
index=False, header=False, sep="\t")`; the samples sheet is passed as the
frame-encoded JSON (same encoding as the datavzrd variables files).
"""

import argparse
import json
import pathlib
import sys

import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from validate_metadata import metadata_from_env, sample_sheet_document  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--samples", help="JSON-encoded samples DataFrame")
    source.add_argument(
        "--samples-from-env",
        action="store_true",
        help="Validate OXO_* metadata environment variables and build the samples frame",
    )
    parser.add_argument("--output", required=True, help="Output groups file")
    parser.add_argument("--log", required=True, help="Log file (stderr redirect)")
    args = parser.parse_args()

    if args.log:
        sys.stderr = open(args.log, "w")

    if args.samples_from_env:
        samples_data = sample_sheet_document(metadata_from_env())
    else:
        samples_data = json.loads(args.samples)
    samples = pd.DataFrame(samples_data["data"], columns=samples_data["columns"])

    samples.groupby("group").apply(
        lambda df: ",".join(df["sample_name"]), include_groups=False
    ).to_csv(args.output, index=False, header=False, sep="\t")


if __name__ == "__main__":
    main()
