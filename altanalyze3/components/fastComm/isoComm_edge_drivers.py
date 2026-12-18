"""Expand numbered hybrid arrows into ranked ligand–receptor interactions."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import pandas as pd

if __package__:
    from . import isoComm_hybrid_plot as hybrid
else:
    import isoComm_hybrid_plot as hybrid

report = hybrid.report
c = hybrid.c
PAIR = hybrid.PAIR
EFFECTS = ["delta", "isoform_contribution"]
EXPORT = [
    "number",
    "driver_rank",
    "assay",
    "sender",
    "receiver",
    "ligand",
    "receptor",
    "source",
    "pathway",
    "delta",
    "isoform_contribution",
    "isoform_share",
    "ligand_term",
    "receptor_term",
    "covariation_term",
    "n_reference",
    "n_case",
    "p",
    "q",
    "interaction",
    "association_count",
]


def ranked_for_numbers(frame, pictured, top, all_edges, registered=False):
    keys = pictured[["number", *PAIR]].drop_duplicates()
    c.require(
        keys.number.is_unique and not keys.duplicated(PAIR).any(),
        "Each number must identify one directed cell-state pair and assay",
    )
    c.require(len(keys) > 0, "No numbered connections")
    counts = keys.groupby("assay").size()
    # Reproduce selection against the full table before expanding any numbered pair.
    if registered:
        candidates = hybrid.connection_candidates(frame, major_only=not all_edges)
        rebuilt = candidates.loc[candidates.driver_rank.le(top)].merge(
            keys, on=PAIR, validate="m:1"
        )
    else:
        rebuilt = hybrid.select_connections(
            frame,
            per_assay=int(counts.max()),
            major_only=not all_edges,
            interactions_per_pair=top,
        )
    signature = ["number", "driver_rank", "interaction", *PAIR]
    saved = pictured[signature + EFFECTS].sort_values(signature).reset_index(drop=True)
    preview = rebuilt.merge(pictured[signature], on=signature, validate="1:1")
    preview = preview[signature + EFFECTS].sort_values(signature).reset_index(drop=True)
    pd.testing.assert_frame_equal(
        saved, preview, check_exact=False, atol=1e-12, rtol=1e-10
    )
    c.require(
        len(preview) == len(pictured), "Displayed interactions failed reproduction"
    )
    c.require(
        np.allclose(
            rebuilt.delta,
            rebuilt.ligand_term + rebuilt.receptor_term + rebuilt.covariation_term,
        ),
        "Score decomposition does not reconcile",
    )
    return rebuilt[EXPORT]


def draw_connection(pdf, rows, mode, top, page_num, cohorts=("Young", "Aged")):
    k = rows.iloc[0]
    title = f"{int(k.number)}   {k.sender} → {k.receiver}"
    axis = "isoform contribution" if mode == "isoform" else "edge change"
    subtitle = (
        f"{hybrid.ASSAYS[k.assay]}   •   {len(rows)} of {k.association_count:,} eligible associations"
        f"   •   Ranked by absolute {axis}   •   {cohorts[1]} minus {cohorts[0]}"
    )
    fig = report.Page(title, subtitle, page_num)
    columns = [
        (44, "Rank"),
        (99, "Ligand → receptor"),
        (421, "Prior"),
        (527, "Δ edge"),
        (632, "Δ isoform"),
        (739, "Isoform share"),
        (850, "Ref / case"),
        (963, "Exact P"),
        (1073, "BH q"),
    ]
    for x, label in columns:
        fig.text(x, 109, label, 10.1, report.SOFT, True)
    for i, row in enumerate(rows.itertuples(index=False)):
        y = 138 + i * 34
        if i % 2 == 0:
            fig.rect(31, y - 12, 1137, 30, "#edf3f4")
        association = row.ligand + " → " + row.receptor
        edge_color = report.RED if row.delta > 0 else report.BLUE
        iso_color = report.RED if row.isoform_contribution > 0 else report.BLUE
        for x, text, col, bold in [
            (44, str(row.driver_rank), report.INK, True),
            (99, association, report.INK, True),
            (421, row.source, report.SOFT, False),
            (527, f"{row.delta:+.4g}", edge_color, True),
            (632, f"{row.isoform_contribution:+.4g}", iso_color, True),
            (739, f"{row.isoform_share:.1%}", report.SOFT, False),
            (850, f"{row.n_reference} / {row.n_case}", report.SOFT, False),
            (963, f"{row.p:.4g}" if np.isfinite(row.p) else "NA", report.SOFT, False),
            (1073, f"{row.q:.4g}" if np.isfinite(row.q) else "NA", report.SOFT, False),
        ]:
            fig.text(
                x, y, text, min(11, 547 / len(text)) if x == 99 else 10.6, col, bold
            )
    detail = (
        "The display uses the same major-isoform eligibility rule as the graph."
        if mode == "isoform"
        else "The display uses all eligible associations for this pair."
    )
    fig.legend(
        [
            f"The heading number identifies the directed connection on the graph. At most {top} distinct molecular associations are shown. {detail}",
            "Δ edge is the change in the full communication score. Δ isoform is the modeled change attributable to the KINNEX endpoint terms.",
            "Isoform share uses absolute ligand, receptor and covariation terms as its denominator. The raw TSV includes all three terms.",
            f"Blue indicates higher in {cohorts[0]}; red indicates higher in {cohorts[1]}. Counts refer to matched reference/case donors for the interaction.",
            "Original two-sided exact donor-label P and source-family BH q; NA means unavailable, never nonsignificant. Ranking adds no new test.",
        ]
    )
    pdf.savefig(fig.fig)
    report.plt.close(fig.fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ranked_interactions", type=Path)
    parser.add_argument("numbered_edges", type=Path)
    parser.add_argument("output_stem", type=Path)
    parser.add_argument(
        "--top", type=int, default=20, choices=range(2, 21), metavar="2–20"
    )
    parser.add_argument(
        "--all-edges", action="store_true", help="Match a graph drawn with --all-edges"
    )
    parser.add_argument("--graph", type=Path, help="Prepend the original graph PDF")
    parser.add_argument("--registered", action="store_true",
                        help="Validate already registered directed pairs against all native candidates")
    parser.add_argument("--cohorts", nargs=2, default=["Young", "Aged"], metavar=("REFERENCE", "CASE"))
    args = parser.parse_args()
    pictured = pd.read_csv(args.numbered_edges, sep="\t").rename(columns={"rank":"driver_rank"})
    rows = ranked_for_numbers(
        pd.read_csv(args.ranked_interactions, sep="\t", low_memory=False),
        pictured,
        args.top,
        args.all_edges,
        args.registered,
    )
    out = args.output_stem
    out.parent.mkdir(parents=True, exist_ok=True)
    c.write(rows, out.with_suffix(".tsv"))
    details = (
        out.with_suffix(".pdf")
        if args.graph is None
        else out.with_name(out.name + "-tables").with_suffix(".pdf")
    )
    from altanalyze3.components.visualization.figure5_style import figure5_font_context
    with figure5_font_context(), report.PdfPages(details) as pdf:
        for index, (_, frame) in enumerate(rows.groupby("number"), 1):
            draw_connection(
                pdf,
                frame,
                "edge" if args.all_edges else "isoform",
                args.top,
                index + int(args.graph is not None),
                tuple(args.cohorts),
            )
    if args.graph is not None:
        import subprocess

        subprocess.run(
            ["pdfunite", str(args.graph), str(details), str(out.with_suffix(".pdf"))],
            check=True,
        )
    print(rows.groupby("number").size().rename("ranked_interactions").to_string())


if __name__ == "__main__":
    main()
