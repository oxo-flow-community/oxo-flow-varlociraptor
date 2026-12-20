"""Build the primer regions table from a primer BED/BEDPE file.

Port of the upstream workflow/scripts/build_primer_regions.py (MIT,
snakemake-workflows dna-seq-varlociraptor v6.10.0), adapted to argv:
  build_primer_regions.py PRIMERS.bed --output PRIMER_REGIONS.tsv --log LOG

The upstream snakemake script API is replaced by positional input + flags.
The parsing is implemented with the Python standard library so the script is
deterministic and testable without pandas, while preserving the upstream
output column layout (chrom, left_start, left_end, right_start, right_end)
and 1-based start conversion. BED rows on the + strand populate the left
primer columns; - strand rows populate the right primer columns. BEDPE rows
with mates on different chromosomes are reported to the log and skipped.
"""

import argparse


def parse_bed(input_path, log_file, out):
    print("chrom\tleft_start\tleft_end\tright_start\tright_end", file=out)
    with open(input_path, newline="") as handle:
        for row_id, line in enumerate(handle):
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6:
                print(
                    "Malformed BED row {} (expected >=6 columns)".format(row_id),
                    file=log_file,
                )
                continue
            chrom, start, end, strand = fields[0], fields[1], fields[2], fields[5]
            if strand == "+":
                print(
                    "{chrom}\t{start}\t{end}\t-1\t-1".format(
                        chrom=chrom, start=int(start) + 1, end=end
                    ),
                    file=out,
                )
            elif strand == "-":
                print(
                    "{chrom}\t-1\t-1\t{start}\t{end}".format(
                        chrom=chrom, start=int(start) + 1, end=end
                    ),
                    file=out,
                )
            else:
                print("Invalid strand in row {}".format(row_id), file=log_file)


def parse_bedpe(input_path, log_file, out):
    print("chrom\tleft_start\tleft_end\tright_start\tright_end", file=out)
    with open(input_path, newline="") as handle:
        for line in handle:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6:
                print(
                    "Malformed BEDPE row (expected >=6 columns): {}".format(
                        "\t".join(fields)
                    ),
                    file=log_file,
                )
                continue
            chrom1, start1, end1, chrom2, start2, end2 = fields[:6]
            if chrom1 != chrom2:
                print(
                    "\t".join(fields),
                    file=log_file,
                )
                continue
            print(
                "\t".join(
                    [chrom1, str(int(start1) + 1), end1, str(int(start2) + 1), end2]
                ),
                file=out,
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("primers_bed", help="Primer BED or BEDPE file")
    parser.add_argument("--output", required=True, help="Output primer regions TSV")
    parser.add_argument("--log", required=True, help="Log file (invalid strands / BEDPE pairs)")
    args = parser.parse_args()

    with open(args.output, "w") as out:
        with open(args.log, "w") as log_file:
            if args.primers_bed.endswith("bedpe"):
                parse_bedpe(args.primers_bed, log_file, out)
            else:
                parse_bed(args.primers_bed, log_file, out)


if __name__ == "__main__":
    main()
