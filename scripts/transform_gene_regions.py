"""Transform Ensembl GTF gene annotations into a BED file.

Port of the upstream workflow/scripts/transform_gene_regions.py (MIT,
snakemake-workflows dna-seq-varlociraptor v6.10.0), adapted to argv:
  transform_gene_regions.py ANNOTATION.gtf --output GENE_ANNOTATION.bed --log LOG

Only GTF `gene` features on chromosomes 1-22, X and Y are kept (no chr
prefix; MT is excluded). The output is a 4-column BED (chromosome, 0-based
start = GTF start - 1, GTF end, gene name or gene_id fallback), matching the
upstream script verbatim; the start is therefore 0-based, not 1-based.
"""

import argparse
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("annotation", help="Ensembl GTF annotation file")
    parser.add_argument("--output", required=True, help="Output BED file")
    parser.add_argument("--log", required=True, help="Log file (stderr redirect)")
    args = parser.parse_args()

    if args.log:
        sys.stderr = open(args.log, "w")

    chromosomes = list(map(str, range(1, 23))) + ["X", "Y"]

    with open(args.annotation, "r") as annotations, open(args.output, "w") as out_file:
        for line in annotations.readlines():
            if line.startswith("#"):
                continue
            line = line.split("\t")
            chromosome = line[0]
            feature = line[2]
            if feature != "gene" or chromosome not in chromosomes:
                continue
            start = str(int(line[3]) - 1)
            end = line[4]
            attrs = {}
            for item in line[8].strip().rstrip(";").split(";"):
                item = item.strip()
                if not item:
                    continue
                key, _, value = item.partition(" ")
                attrs[key] = value.strip().strip('"')
            gene = attrs.get("gene_name", attrs["gene_id"])
            print("\t".join([chromosome, start, end, gene]), file=out_file)


if __name__ == "__main__":
    main()
