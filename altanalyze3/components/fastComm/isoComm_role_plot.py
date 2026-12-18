"""Rank isoform mechanism changes among biologically comparable endpoints."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

if __package__:
    from . import isoComm_hybrid_plot as hybrid
else:
    import isoComm_hybrid_plot as hybrid

c = hybrid.c
CHANNELS = {
    "ligand-binding": ("binding_delta", "Ligand binding"),
    "receptor-binding": ("binding_delta", "Receptor binding"),
    "receptor-signaling": ("receptor_delta", "Receptor signaling"),
    "receptor-insertion": (
        "inserted_ectodomain_delta",
        "Receptor ectodomain insertion",
    ),
    "response-target": ("pathway_delta", "Response targets"),
    "secreted-product": ("secreted_product_delta", "Secreted products"),
    "soluble-receptor": ("soluble_delta", "Soluble receptor candidates"),
}


def rank_roles(components, roles, architecture):
    c.require(not components.duplicated(["state", "gene"]).any(), "Repeated component")
    roles = roles.groupby("role").gene.agg(set)
    secreted = set(
        architecture.loc[architecture.reference_location.eq("secreted"), "gene"]
    )
    tables = []
    for mode, (metric, _) in CHANNELS.items():
        if mode == "secreted-product":
            genes = secreted
        elif mode == "response-target":
            genes = roles["response"]
        elif mode == "ligand-binding":
            genes = roles["ligand"]
        else:
            genes = roles["receptor"]
        t = components.loc[
            components.gene.isin(genes),
            ["state", "gene", "n_case", "n_reference", metric],
        ].copy()
        t.rename(columns={metric: "delta"}, inplace=True)
        c.require(np.isfinite(t.delta).all(), f"Invalid {metric}")
        t["absolute_delta"] = t.delta.abs()
        t["mechanism"] = mode
        t["tested"] = t.groupby("state").gene.transform("size")
        t["rank"] = (
            t.groupby("state")
            .absolute_delta.rank(method="min", ascending=False)
            .astype(int)
        )
        tables.append(t)
    return pd.concat(tables, ignore_index=True).sort_values(
        ["state", "mechanism", "rank", "gene"]
    )


def select_contexts(table, contexts):
    panels = []
    for state, channel in contexts:
        panel = table.loc[table.state.eq(state) & table.mechanism.eq(channel)]
        c.require(len(panel) > 0, f"No eligible results for {channel} in {state}")
        # Ties at the cutoff are retained in the output and reported in the image.
        panel = panel[panel["rank"].le(20) & panel.absolute_delta.gt(0)].copy()
        panels.append((state, CHANNELS[channel][1], panel))
    return panels


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("components", type=Path)
    parser.add_argument("roles", type=Path)
    parser.add_argument("architecture", type=Path)
    parser.add_argument("hybrid_rankings", type=Path)
    parser.add_argument("output_stem", type=Path)
    parser.add_argument(
        "--context", nargs=2, action="append", metavar=("STATE", "ROLE"), required=True
    )
    args = parser.parse_args()
    c.require(
        1 <= len(args.context) <= 4
        and len({tuple(x) for x in args.context}) == len(args.context),
        "Display one to four distinct state-role contexts",
    )
    c.require(
        all(role in CHANNELS for _, role in args.context),
        f"Valid roles are {list(CHANNELS)}",
    )
    role_ranks = rank_roles(
        c.table(args.components),
        c.table(args.roles),
        pd.read_csv(
            args.architecture, sep="\t", usecols=["gene", "reference_location"]
        ),
    )
    panels = select_contexts(role_ranks, args.context)
    args.output_stem.parent.mkdir(parents=True, exist_ok=True)
    c.write(
        role_ranks,
        args.output_stem.with_name(args.output_stem.name + "_all_roles.tsv.gz"),
    )
    c.write(
        pd.concat([t for _, _, t in panels]),
        args.output_stem.with_name(args.output_stem.name + "_top20.tsv"),
    )
    ranked = c.table(args.hybrid_rankings, low_memory=False)
    c.require(
        set(ranked.assay) == set(hybrid.ASSAYS), "Expected a pooled hybrid ranking"
    )
    displayed = hybrid.select_connections(ranked, per_assay=3, major_only=True)
    ranked["BH05"] = ranked.q.le(0.05)
    summary = (
        ranked.groupby("assay")
        .agg(tested=("interaction", "size"), BH05=("BH05", "sum"))
        .reindex(hybrid.ASSAYS)
        .reset_index()
    )
    c.write(displayed, args.output_stem.with_name(args.output_stem.name + "_edges.tsv"))
    hybrid.plot(
        displayed, summary, args.output_stem, major=True, limit=3, role_panels=panels
    )


if __name__ == "__main__":
    main()
