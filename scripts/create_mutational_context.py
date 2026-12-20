"""Create the trinucleotide context and mutation-count tables.

Port of the upstream workflow/scripts/create_mutational_context.py (MIT,
snakemake-workflows dna-seq-varlociraptor v6.10.0), adapted to argv:
  create_mutational_context.py CALLS.bcf REF.fasta --sample-alias ALIAS
    --group GROUP --vafs 5,10,...,100 --output-context CONTEXT.tsv
    --output-counts COUNTS.tsv --log LOG

The upstream snakemake script API is replaced by positional inputs + flags
(the vaf thresholds are comma-joined, matching the rule's --vafs argument).
Diagnostics are written to the log file (sys.stderr is redirected to it).
Records with multiple alternate alleles abort with exit code 1; non-SNV
records are skipped with a log message. A reference-base mismatch aborts with
exit code 1 instead of the upstream bare exit() (which returned status 0 and
silently turned scientific mismatches into an exit-0 step). Outputs are
written only after the full callset validates.
"""

import argparse
import csv
import sys


class ContextError(Exception):
    """Fatal validation error (non-zero exit)."""


def get_ref_triplet(ref_seq, variant_pos):
    left_idx = variant_pos - 1 if variant_pos > 0 else 0
    right_idx = variant_pos + 2
    return ref_seq[left_idx:right_idx]


def parse_vafs(vafs):
    values = []
    for raw in str(vafs).split(","):
        value = int(raw.strip())
        if value < 1 or value > 100:
            raise ContextError(f"VAF threshold out of range (1..100): {value}")
        values.append(value)
    if not values:
        raise ContextError("at least one VAF threshold is required")
    return values


def collect_substitutions(bcf_records, reference, sample_alias, log):
    """Validate records against the reference and return (triplet, alt, AF)."""
    current_chrom_id = None
    current_chrom_seq = None
    single_base_substitutions = []
    for bcf_record in bcf_records:
        variant_chrom = bcf_record.chrom
        variant_pos = bcf_record.pos - 1
        ref_base = bcf_record.ref
        alt_bases = bcf_record.alts
        if alt_bases is None or len(alt_bases) == 0:
            print(
                f"Record skipped - No ALT: {variant_chrom}\t{variant_pos}",
                file=log,
            )
            continue
        if len(alt_bases) > 1:
            print("Record has mutliple alterations", file=log)
            print(f"{variant_chrom}\t{variant_pos}", file=log)
            raise ContextError("record has multiple alternate alleles")
        if len(ref_base) != 1 or len(alt_bases[0]) != 1:
            print(
                f"Record skipped - No SNV: {variant_chrom}\t{variant_pos}",
                file=log,
            )
            continue
        while variant_chrom != current_chrom_id:
            try:
                current_chrom = next(reference)
            except StopIteration as exc:
                raise ContextError(
                    f"reference FASTA does not contain chromosome {variant_chrom}"
                ) from exc
            current_chrom_id = current_chrom.id
            current_chrom_seq = current_chrom.seq
        ref_triplet = get_ref_triplet(current_chrom_seq, variant_pos)
        if len(ref_triplet) != 3 or ref_triplet[1] != ref_base:
            print(
                f"Error: Missmatching reference base: {variant_chrom}\t{variant_pos}\t{ref_base}\t{ref_triplet}",
                file=log,
            )
            raise ContextError(
                f"reference base mismatch at {variant_chrom}:{variant_pos + 1}"
            )
        try:
            allele_frequency = float(bcf_record.samples[sample_alias]["AF"][0])
        except (KeyError, TypeError, IndexError, ValueError) as exc:
            raise ContextError(
                f"missing AF for sample {sample_alias} at {variant_chrom}:{variant_pos + 1}"
            ) from exc
        single_base_substitutions.append((ref_triplet, alt_bases[0], allele_frequency))
    return single_base_substitutions


def write_tables(substitutions, sample_name, vafs, output_context, output_counts):
    """Write context and VAF-threshold count TSVs (stdlib, deterministic)."""
    with open(output_context, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["Triplet", "Alt", "AF", "Sample"])
        for triplet, alt, af in substitutions:
            writer.writerow([triplet, alt, af, sample_name])

    with open(output_counts, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["Minimum VAF", "Mutation Count"])
        for min_vaf in vafs:
            threshold = min_vaf / 100
            count = sum(1 for _, _, af in substitutions if af >= threshold)
            writer.writerow([threshold, count])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bcf", help="Variant callset (BCF/VCF)")
    parser.add_argument("ref", help="Reference FASTA")
    parser.add_argument("--sample-alias", required=True, help="Sample column to read AF from")
    parser.add_argument("--group", required=True, help="Group name stamped into the context table")
    parser.add_argument("--vafs", required=True, help="Comma-separated VAF thresholds in percent")
    parser.add_argument("--output-context", required=True, help="Output context TSV")
    parser.add_argument("--output-counts", required=True, help="Output mutation counts TSV")
    parser.add_argument("--log", required=True, help="Log file (stderr redirect)")
    args = parser.parse_args(argv)

    with open(args.log, "w") as log:
        try:
            from Bio import SeqIO
            import pysam

            vafs = parse_vafs(args.vafs)
            reference = SeqIO.parse(args.ref, "fasta")
            bcf = pysam.VariantFile(args.bcf)
            substitutions = collect_substitutions(
                bcf, reference, args.sample_alias, log
            )
            write_tables(
                substitutions,
                args.group,
                vafs,
                args.output_context,
                args.output_counts,
            )
        except ContextError as error:
            print(f"ERROR: {error}", file=log)
            return 1
        except Exception as error:  # unexpected I/O or parser failures stay fatal
            print(f"ERROR: {type(error).__name__}: {error}", file=log)
            return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
