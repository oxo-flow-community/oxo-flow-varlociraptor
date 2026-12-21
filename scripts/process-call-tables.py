"""Postprocess the vembrane variants table for the datavzrd report.

Port of the upstream workflow/scripts/process-call-tables.py (MIT,
snakemake-workflows dna-seq-varlociraptor v6.13.1), adapted to argv:
  process-call-tables.py CALLS.parquet --output OUT.parquet --sorting '[...]' --log LOG
      [--population-db POPULATION_DB.bcf]

The script keeps the upstream column semantics: canonical/ManE+Clinical
transcript rows, probability column cleanup, VAF binning, and when
--population-db is given (upstream `population_db` input, present for the
gated population_db_activate branch) per-sample population allele frequencies
in the `population` report column (upstream PopulationDb.annotate_row). The
call tables are parquet since upstream v6.11.0 (list-valued vembrane columns
need no TSV string encoding anymore; the float formatting pre-pass of v6.10.0
was dropped upstream in the same step — the report applies per-column display
precision instead).
"""

from typing import Generator

import argparse
import json
import sys

import numpy as np
import pandas as pd
import pysam

PROB_EPSILON = 0.01  # columns with all probabilities below will be dropped


def write(df, path):
    df["mane_plus_clinical"][df["mane_plus_clinical"].notna()] = True
    if not df.empty:
        remaining_columns = df.dropna(how="all", axis="columns").columns.tolist()
        # ensure that these columns are always kept
        remaining_columns.extend(["revel", "hgvsp", "symbol", "hgvsc", "hgvsg"])
        remaining_columns = [col for col in df.columns if col in remaining_columns]
        df = df[remaining_columns]
    df.to_parquet(path, index=False)


def drop_cols_by_predicate(df, columns, predicate):
    predicate_true_cols = [
        col for col in columns if predicate(df[col].astype(float)).all()
    ]
    return df.drop(labels=predicate_true_cols, axis="columns")


def drop_low_prob_cols(df):
    return drop_cols_by_predicate(
        df,
        df.columns[df.columns.str.startswith("prob: ")],
        lambda probs: probs <= PROB_EPSILON,
    )


def get_vaf_columns(df):
    return df.columns[df.columns.str.endswith(": allele frequency")]


def get_samples(df):
    return list(get_vaf_columns(df).str.replace(": allele frequency", ""))


def get_vartype(rec):
    ref_allele = rec["reference allele"]
    alt_allele = rec["alternative allele"]
    if alt_allele == "<DEL>" or (len(ref_allele) > 1 and len(alt_allele) == 1):
        return "deletion"
    elif alt_allele == "<INS>" or (len(alt_allele) > 1 and len(ref_allele) == 1):
        return "insertion"
    elif alt_allele == "<INV>":
        return "inversion"
    elif alt_allele == "<DUP>":
        return "duplication"
    elif alt_allele == "<TDUP>":
        return "tandem duplication"
    elif alt_allele == "<CNV>":
        return "copy number variation"
    elif alt_allele.startswith("<"):
        # catch other special alleles
        return "complex"
    elif len(alt_allele) == 1 and len(ref_allele) == 1:
        return "snv"
    elif len(alt_allele) == len(ref_allele):
        return "mnv"
    elif len(alt_allele) > 1 and len(ref_allele) > 1:
        return "replacement"
    else:
        return "breakend"


def order_impact(df):
    order_impact = ["MODIFIER", "LOW", "MODERATE", "HIGH"]
    df["impact"] = pd.Categorical(df["impact"], order_impact)


def sort_calls(df, sorting):
    df.sort_values(sorting, ascending=False, inplace=True)


def reorder_prob_cols(df):
    prob_df = df.filter(regex="^prob: ")
    if not prob_df.empty:
        prob_sums = prob_df.sum().sort_values(ascending=False)
        ordered_columns = prob_sums.keys()
        indexes = [df.columns.get_loc(col) for col in ordered_columns]
        start_index = min(indexes)
        updated_columns = df.columns.drop(labels=ordered_columns)
        for i, col in enumerate(ordered_columns):
            updated_columns = updated_columns.insert(start_index + i, col)
        df = df.reindex(columns=updated_columns)
    return df


def reorder_vaf_cols(df):
    vaf_columns = df.filter(regex=": allele frequency$").columns
    other_columns = df.drop(columns=vaf_columns).columns
    split_index = other_columns.get_loc("consequence")
    left_columns = other_columns[0:split_index]
    right_columns = other_columns[split_index:]
    reordered_columns = left_columns.append([vaf_columns, right_columns])
    return df[reordered_columns]


def cleanup_dataframe(df):
    df = drop_low_prob_cols(df)
    df = reorder_prob_cols(df)
    df = reorder_vaf_cols(df)
    return df


def bin_max_vaf(df, samples):
    af_columns = [f"{sample}: allele frequency" for sample in samples]
    max_vaf = df[af_columns].apply("max", axis=1)
    df["binned max vaf"] = pd.cut(
        max_vaf, [0, 0.33, 0.66, 1.0], labels=["low", "medium", "high"]
    )
    df["binned max vaf"] = pd.Categorical(
        df["binned max vaf"], ["low", "medium", "high"]
    )
    return df


class PopulationDb:
    """Annotate a call with per-sample population AFs (upstream verbatim)."""

    def __init__(self, path):
        self.contig = None
        self.pos = None
        self._variants = None
        self.bcf = pysam.VariantFile(path)

    def variants(
        self, contig: str, pos: int, alt: str
    ) -> Generator[pysam.VariantRecord, None, None]:
        """Return variants at given position"""
        if not self._is_in_interval(contig, pos):
            self.contig = contig
            self.pos = pos
            self._variants = self._load_variants()
        for variant in self._variants:
            if variant.pos == pos and variant.alts[0] == alt:
                yield variant
            if variant.pos > pos:
                break

    def annotate_row(self, row):
        # TODO: deal with SVs
        db_vars = self.variants(
            row["chromosome"], row["position"], row["alternative allele"]
        )
        return ",".join(
            [
                f"{name}:{sample['AF'][0]:0.2f}"
                for variant in db_vars
                for name, sample in zip(
                    self.bcf.header.samples, variant.samples.values()
                )
                if sample["AF"][0] and sample["AF"][0] > 0.0
            ]
        )

    def _load_variants(self):
        # Upstream caches the pysam fetch iterator across queries inside the
        # 1 kb window; a query that breaks on the next variant leaves that
        # variant consumed for the following query. Materialize the window so
        # every call in the interval sees the same records.
        return list(self.bcf.fetch(str(self.contig), self.pos - 1, self.end))

    @property
    def end(self):
        return self.pos + 1000

    def _is_in_interval(self, contig: str, pos: int):
        return (
            self.pos is not None
            and self.contig == contig
            and self.pos <= pos <= self.end
        )


def select_spliceai_effect(calls):
    spliceai_columns = calls.filter(regex="^spliceai ", axis=1)
    max_spliceai_effects = (
        spliceai_columns.idxmax(axis=1).astype(str).str.removeprefix("spliceai ") + ": "
    )
    max_score = spliceai_columns.max(axis=1)
    # Do not annotate effect for variants with high uncertainty (prob below 0.2)
    max_spliceai_effects[max_score < 0.2] = np.nan
    col_index = calls.columns.get_loc("spliceai acceptor gain")
    calls = calls.drop(spliceai_columns.columns, axis=1)
    calls.insert(col_index, "spliceai_effect", max_spliceai_effects)
    calls.insert(col_index, "spliceai", max_score)
    return calls


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("calls", help="Input variants table parquet (vembrane output)")
    parser.add_argument("--output", required=True, help="Output parquet")
    parser.add_argument("--sorting", required=True, help="JSON list of columns to sort by")
    parser.add_argument("--log", required=True, help="Log file (stderr redirect)")
    parser.add_argument(
        "--population-db",
        default=None,
        help="Cleaned population BCF (population_db_activate branch); adds the `population` column",
    )
    args = parser.parse_args(argv)

    if args.log:
        sys.stderr = open(args.log, "w")

    sorting = json.loads(args.sorting)

    calls = pd.read_parquet(args.calls)
    calls["clinical significance"] = (
        calls["clinical significance"]
        .apply(sorted)
        .apply(",".join)
    )
    calls["consequence"] = calls["consequence"].apply(sorted).apply(",".join).apply(lambda value: value.replace("_", " "))

    # format AFD columns
    for col in calls.columns:
        if col.endswith(": allele frequency distribution"):
            calls[col] = calls[col].apply(",".join)

    calls["protein alteration (short)"] = (
        calls["protein alteration (short)"].apply("/".join)
    )

    # join any other list-valued column (e.g. a multi-valued VEP field requested
    # via tables/output/annotation_fields)
    for col in calls.columns:
        if calls[col].map(lambda value: isinstance(value, np.ndarray)).any():
            calls[col] = calls[col].apply(
                lambda value: (
                    ",".join(map(str, value)) if isinstance(value, np.ndarray) else value
                )
            )

    samples = get_samples(calls)

    if calls.columns.str.endswith(": allele frequency").any():
        calls = bin_max_vaf(calls, samples)

    if args.population_db and not calls.empty:
        population_db = PopulationDb(args.population_db)
        calls["population"] = calls.apply(
            population_db.annotate_row, axis="columns"
        ).replace("", np.nan)

    if not calls.empty:
        # these below only work on non empty dataframes
        calls["vartype"] = calls.apply(get_vartype, axis="columns")
        order_impact(calls)
        sort_calls(calls, sorting)
    else:
        calls["vartype"] = []

    calls.set_index("gene", inplace=True, drop=False)

    if calls.columns.str.startswith("spliceai ").any():
        calls = select_spliceai_effect(calls)

    canonical = calls["canonical"].notnull()
    mane_plus_clinical = calls["mane_plus_clinical"].notnull()
    canonical_mane = canonical | mane_plus_clinical

    final_calls = calls[canonical_mane]
    final_calls = cleanup_dataframe(final_calls)
    write(final_calls, args.output)


if __name__ == "__main__":
    main()
