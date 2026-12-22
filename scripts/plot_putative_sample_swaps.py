"""Plot the putative sample swaps detected by somalier relate.

Port of the upstream workflow/scripts/plot_putative_sample_swaps.py (MIT,
snakemake-workflows dna-seq-varlociraptor v6.11.0), adapted to argv:
  plot_putative_sample_swaps.py --pairs all.pairs.tsv
    --samples '{"columns": [...], "data": [...]}' --graph GRAPH.html --heatmap HEATMAP.html --log LOG
  or --samples-from-env to validate OXO_* metadata environment variables

The upstream logic is kept verbatim: pairs restricted to high-relatedness
edges, the connected components that are group-impure (or singletons) define
the plotted subset, a spring layout draws the graph (edges coloured by
relatedness, nodes by group), and the heatmap shows relatedness (square) and
concordance (circle) for all pairs. The samples sheet is passed as the
frame-encoded JSON (same encoding as the datavzrd variables files).
"""

import argparse
import json
import pathlib
import sys

import polars as pl
import networkx as nx
import altair as alt
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from validate_metadata import metadata_from_env, sample_sheet_document  # noqa: E402


def plot(pairs_path, samples_data, graph_out, heatmap_out):
    samples = pl.from_pandas(
        pd.DataFrame(samples_data["data"], columns=samples_data["columns"])
    ).select("sample_name", "group")

    # read pair data and restrict to pairs that have a high concordance
    pairs = (
        pl.read_csv(
            pairs_path,
            separator="\t",
            schema_overrides={"#sample_a": pl.String, "sample_b": pl.String},
        )
        .rename({"#sample_a": "sample_a"})
        .join(samples, left_on="sample_a", right_on="sample_name", how="left", suffix="_a")
        .join(samples, left_on="sample_b", right_on="sample_name", how="left", suffix="_b")
    )

    # obtain graph of only highly related samples
    graph = nx.from_pandas_edgelist(
        pairs.filter(
            (pl.col("relatedness") >= 0.9) | (pl.col("group") == pl.col("group_b"))
        ),
        source="sample_a",
        target="sample_b",
    )

    # reduce to connected components that are impure or singletons
    impure_subset = set()
    for component in nx.connected_components(graph):
        component_samples = samples.filter(pl.col("sample_name").is_in(component))
        if (
            component_samples.get_column("group").unique().len() > 1
        ) or component_samples.height == 1:
            impure_subset.update(component)
            # add all samples of impure groups
            for group in component_samples.get_column("group").unique():
                impure_subset.update(
                    samples.filter(pl.col("group") == group)
                    .get_column("sample_name")
                    .to_list()
                )

    # generate layout
    layout = nx.spring_layout(graph.subgraph(impure_subset), seed=2798791)
    coords = pl.DataFrame(
        {
            "sample_name": layout.keys(),
            "x": [pos[0] for pos in layout.values()],
            "y": [pos[1] for pos in layout.values()],
        },
        schema={
            "sample_name": str,
            "x": float,
            "y": float,
        },  # needed in case the layout is empty
    )

    # add coords to sample sheet and only keep samples that are of interest
    data = samples.join(coords, how="inner", on="sample_name")

    # add edges for visualization and encode strength
    edges = (
        pairs.select(
            "sample_a",
            "sample_b",
            "relatedness",
            "concordance",
        )
        .with_columns((pl.col("relatedness") >= 0.9).alias("highly_similar"))
        .join(
            coords.rename({"sample_name": "sample_a", "x": "x_a", "y": "y_a"}),
            on="sample_a",
            how="inner",
        )
        .join(
            coords.rename({"sample_name": "sample_b", "x": "x_b", "y": "y_b"}),
            on="sample_b",
            how="inner",
        )
    )

    # plot
    base = alt.Chart(data).encode(alt.X("x").axis(None), alt.Y("y").axis(None))
    (
        alt.Chart(
            edges.filter(
                pl.col("sample_a").is_in(impure_subset)
                & pl.col("sample_b").is_in(impure_subset)
                & (pl.col("relatedness") >= 0.5)
            )
        )
        .mark_line(clip=False)
        .encode(
            alt.X("x_a").axis(None),
            alt.Y("y_a").axis(None),
            alt.X2("x_b"),
            alt.Y2("y_b"),
            alt.StrokeWidth("highly_similar", type="ordinal")
            .scale(
                domain=[False, True],
                range=[0.5, 2],
            )
            .title("relatedness >= 0.9"),
            alt.Color("relatedness").scale(scheme="viridis", domain=[-1, 1], reverse=True),
            alt.Opacity("relatedness").scale(domain=[-1, 1]),
        )
        + base.mark_circle(tooltip=True, clip=False, size=100, opacity=1.0).encode(
            alt.Color("group").scale(scheme="category20")
        )
        + base.mark_text(dx=5, dy=5, clip=False, align="left").encode(
            alt.Text("sample_name")
        )
    ).properties(width="container",).interactive().configure_view(stroke=None).save(
        graph_out
    )

    base_heatmap = alt.Chart(pairs).encode(
        alt.X("sample_a"),
        alt.Y("sample_b"),
        tooltip=["sample_a", "sample_b", "relatedness", "concordance"],
    )

    (
        base_heatmap.mark_rect().encode(
            alt.Color("relatedness").scale(scheme="viridis", domain=[-1, 1], reverse=True),
        )
        + base_heatmap.mark_circle(size=100).encode(
            alt.Color("concordance").scale(scheme="viridis", domain=[-1, 1], reverse=True),
        )
    ).configure_view(stroke=None).save(heatmap_out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pairs", required=True, help="somalier relate all.pairs.tsv")
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--samples", help="JSON-encoded samples DataFrame")
    source.add_argument(
        "--samples-from-env",
        action="store_true",
        help="Validate OXO_* metadata environment variables and build the samples frame",
    )
    parser.add_argument("--graph", required=True, help="Output graph HTML")
    parser.add_argument("--heatmap", required=True, help="Output heatmap HTML")
    parser.add_argument("--log", required=True, help="Log file (stderr redirect)")
    args = parser.parse_args()

    if args.log:
        sys.stderr = open(args.log, "w")

    if args.samples_from_env:
        samples_data = sample_sheet_document(metadata_from_env())
    else:
        samples_data = json.loads(args.samples)
    plot(args.pairs, samples_data, args.graph, args.heatmap)


if __name__ == "__main__":
    main()
