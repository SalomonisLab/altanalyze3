"""Draw an age-comparison network from all eligible isoComm assay combinations."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

if __package__:
    from . import isoComm_report as report
else:
    import isoComm_report as report

c = report.core
ASSAYS = {
    "ISO-ISO": "KINNEX → KINNEX",
    "GE-ISO": "Short reads → KINNEX",
    "ISO-GE": "KINNEX → short reads",
    "GE-GE": "Short reads → short reads",
}
PAIR = ["assay", "sender", "receiver"]


def connection_candidates(frame, major_only=False):
    """All eligible molecular drivers for each directed pair and assay."""
    score = "isoform_contribution" if major_only else "delta"
    eligible = frame[frame.sender.ne(frame.receiver)].copy()
    if major_only:
        eligible = eligible[eligible.major_driver]
    for name in ("ligand", "receptor"):
        canonical = {
            v: "+".join(sorted(c.scoring.split_complex(v)))
            for v in eligible[name].unique()
        }
        eligible[name + "_key"] = eligible[name].map(canonical)
    association = ["ligand_key", "receptor_key"]
    eligible["magnitude"] = eligible[score].abs()
    eligible = eligible.sort_values(
        ["magnitude", "interaction", "sender", "receiver"],
        ascending=[False, True, True, True],
    ).drop_duplicates(PAIR + association)
    groups = eligible.groupby(PAIR, sort=False)
    eligible["association_count"] = groups.interaction.transform("size")
    eligible["driver_rank"] = groups.cumcount() + 1
    multiple = eligible[eligible.association_count.ge(2)].copy()
    return multiple


def select_connections(frame, per_assay=2, major_only=False, interactions_per_pair=2):
    multiple = connection_candidates(frame, major_only)
    leaders = multiple[multiple.driver_rank.eq(1) & multiple.magnitude.gt(1e-12)]
    rows = []
    drawn = set()
    for assay in ASSAYS:
        used_leads = set()
        accepted = 0
        for row in leaders[leaders.assay.eq(assay)].itertuples():
            pair = frozenset((row.sender, row.receiver))
            lead = row.ligand_key, row.receptor_key
            if pair in drawn or lead in used_leads:
                continue
            rows.append((len(rows) + 1, row.assay, row.sender, row.receiver))
            drawn.add(pair)
            used_leads.add(lead)
            accepted += 1
            if accepted == per_assay:
                break
    keys = pd.DataFrame(rows, columns=["number", *PAIR])
    return (
        multiple[multiple.driver_rank.le(interactions_per_pair)]
        .merge(keys, on=PAIR, how="inner", validate="m:1")
        .sort_values(["number", "driver_rank"])
    )


def role_rank_panels(p, panels):
    p.line(32, 548, 575, 548, report.INK, 0.8)
    p.text(
        32, 565, "Top 20 isoform changes by state and mechanism", 11, report.INK, True
    )
    for i, (state, mechanism, rows) in enumerate(panels):
        x, y = 32 + i % 2 * 277, 580 + i // 2 * 142
        p.rect(x, y, 268, 135, "#edf3f4")
        p.text(x + 8, y + 12, state, 10.1, report.INK, True)
        p.text(x + 8, y + 25, mechanism, 8.7, report.SOFT, True)
        for j, row in enumerate(rows.head(20).itertuples()):
            label = f"{row.rank:2d}  {row.gene}"
            x_ = x + 8 + j // 10 * 130
            color = report.RED if row.delta > 0 else report.BLUE
            p.text(
                x_,
                y + 37 + (j % 10) * 10,
                label,
                min(8.5, 132 / len(label)),
                color,
                True,
            )
        if len(rows) > 20:
            p.text(
                x + 253,
                y + 25,
                f"+{len(rows)-20} ties",
                7.3,
                report.SOFT,
                False,
                "right",
            )


def plot(table, summary, stem, major, limit, annotations=None, role_panels=None):
    report_title = "Aging marrow communication in the pooled hybrid"
    description = (
        "KINNEX and pooled TNC+ / CD271+ short reads   •   Aged minus young   •   "
    )
    description += (
        "Major isoform drivers" if major else "All eligible communication tests"
    )
    c.require(annotations is None or role_panels is None, "Choose one evidence display")
    offset = 250 if annotations is not None else 0
    if annotations is not None:
        report_title = "Aging marrow hybrid network with splice evidence"
        description = "KINNEX and pooled TNC+ / CD271+   •   Aged minus young   •   LTB, TGFBR2, PLSCR1 and CRHBP"
    p = report.Page(report_title, description, 1)
    if annotations is not None:
        p.fig.set_size_inches(1200 / 72, 1240 / 72)
        p.ax.set_ylim(1240, 0)
        p.text(
            32,
            100,
            "A    Splice evidence for the four requested genes",
            13,
            report.INK,
            True,
        )
        for i, item in enumerate(annotations.itertuples(index=False)):
            x, y = 32 + (i % 2) * 570, 117 + (i // 2) * 107
            p.rect(x, y, 552, 98, "#edf3f4" if i < 2 else "#f4f2f8")
            p.text(x + 12, y + 17, item.label, 13.5, report.INK, True)
            p.text(x + 12, y + 38, item.evidence, 9.8, report.INK, True)
            p.text(x + 12, y + 58, item.observation, 9.5, report.SOFT)
            p.text(x + 12, y + 78, item.rank, 9.4, report.SOFT)
        p.line(32, 338, 1168, 338, report.INK, 1)
    graph_letter, table_letter = ("B", "C") if offset else ("A", "B")
    p.text(
        32,
        110 + offset,
        f"{graph_letter}    Automatically selected hybrid network",
        13,
        report.INK,
        True,
    )
    p.text(
        612,
        110 + offset,
        f"{table_letter}    Two leading ligand–receptor associations per connection",
        13,
        report.INK,
        True,
    )
    if table.empty:
        p.text(
            32,
            180 + offset,
            "No connections meet the requested display rule.",
            12,
            report.SOFT,
        )
    else:
        top = table[table.driver_rank.eq(1)].sort_values("number").copy()
        top["delta"] = np.sign(top.delta) * 0.32
        top.attrs.update(case="aged", ref="young")
        # Shift the network and its legends together without altering any edge coordinates.
        original_axes = p.ax
        if offset:
            upper, lower = original_axes.get_ylim()
            p.ax = p.fig.add_axes(
                original_axes.get_position(),
                xlim=original_axes.get_xlim(),
                ylim=(upper - offset, lower - offset),
                facecolor="none",
            )
            p.ax.axis("off")
        elif role_panels is not None:
            p.ax = p.fig.add_axes(
                (0.012, 1 - (52 + 985 * 0.73) / 985, 0.96, 0.73),
                xlim=(0, 1200),
                ylim=(985, 0),
                facecolor="none",
            )
            p.ax.axis("off")
        report.network(p, top)
        p.fig.canvas.draw()
        for artist in p.ax.texts:
            if artist.get_text() in set(top.sender) | set(top.receiver):
                bounds = artist.get_window_extent().transformed(
                    p.ax.transData.inverted()
                )
                if bounds.x0 < 12 or bounds.x1 > 588:
                    artist.set_text(artist.get_text().replace(" ", "\n", 1))
                    artist.set_fontsize(8.3)
        p.ax = original_axes

    for x, name in [
        (612, "Cell states and ligand–receptor associations"),
        (900, "Δ edge"),
        (968, "Isoform term"),
        (1046, "Y/A"),
        (1110, "BH q"),
    ]:
        p.text(x, 140 + offset, name, 9.2, report.SOFT, True)
    for number, pair in table.groupby("number", sort=True):
        top = pair.iloc[0]
        y = 168 + offset + 79 * (number - 1)
        if number % 2:
            p.rect(608, y - 14, 560, 72, "#edf3f4")
        color = report.RED if top.delta > 0 else report.BLUE
        p.dot(622, y + 2, 9, color)
        p.text(622, y + 2, str(number), 9, "white", True, "center")
        cells = top.sender + " → " + top.receiver
        p.text(640, y + 1, cells, min(10.4, 410 / len(cells)), report.INK, True)
        p.text(900, y + 1, ASSAYS[top.assay], 9.1, report.INK, True)
        for i, row in enumerate(pair.itertuples()):
            loc = y + 22 + 20 * i
            label = row.ligand + " → " + row.receptor
            p.text(640, loc, label, min(10, 387 / len(label)), report.INK, True)
            p.text(
                900,
                loc,
                f"{row.delta:+.3g}",
                10,
                report.RED if row.delta > 0 else report.BLUE,
                True,
            )
            p.text(968, loc, f"iso {row.isoform_contribution:+.3g}", 8.8, report.SOFT)
            p.text(1046, loc, f"{row.n_reference}/{row.n_case}", 9.7, report.SOFT)
            p.text(1110, loc, f"{row.q:.3f}", 9.7, report.SOFT)
    if role_panels is None:
        p.text(
            32,
            702 + offset,
            "Assay combinations in the full screen",
            12,
            report.INK,
            True,
        )
        for i, row in enumerate(summary.itertuples()):
            p.text(32, 730 + offset + i * 25, ASSAYS[row.assay], 10.5, report.INK)
            p.text(
                255, 730 + offset + i * 25, f"{row.tested:,} tested", 10.5, report.SOFT
            )
            p.text(
                390, 730 + offset + i * 25, f"{row.BH05:,} at BH 5%", 10.5, report.SOFT
            )
    else:
        role_rank_panels(p, role_panels)
    ranked = (
        "absolute isoform contribution" if major else "absolute aged-minus-young change"
    )
    legend = [
        f"The graph shows up to {limit} connections per assay ranked by {ranked}. Each displayed connection has at least two distinct eligible associations.",
        "Within each assay, a leading association labels at most one pair. Reciprocal directions are drawn once. All tests remain in the ranking table.",
        "An arrow uses the direction of its leading association. Arrow thickness is fixed. Node color uses the share of outgoing arrows. Score magnitudes differ across assays.",
        "Pooled short-read expression uses captured cell fractions. KINNEX endpoints use within-gene isoform composition. Y/A gives matched young and aged donor counts.",
        "Tests used exact two-sided donor-label permutations with at least three matched donors per arm. BH q values come from the original KINNEX and hybrid test families.",
        (
            "The optional major-driver rule uses the same-direction isoform contribution and specified minimum absolute share. All eligible tests remain available."
            if major
            else "CellChatDB and NicheNet associations, including overlapping priors, are tested in the full model. The visible table merges identical molecular pairs."
        ),
    ]
    if annotations is None:
        if role_panels is not None:
            legend[1] = (
                "Left inserts show the top 20 nonzero changes in each state and mechanism. Gene color reports direction of the component change."
            )
            legend[-1] = (
                "The gene ranks compare all eligible genes with the indicated role. Component ranks are separate from the numbered communication edges."
            )
        p.legend(legend)
    else:
        p.line(32, 1133, 1168, 1133, report.INK, 1)
        legend = [
            "Panel A adds requested annotations after ranking. Panels B–C use the full ranked hybrid network. Effect scores and read-usage contrasts have different units.",
            *legend[:1],
            "Arrow color reports the sign of the leading edge. Node color reports outgoing arrow share. Assay scores differ in scale.",
            "Y/A gives young and aged donor counts. Edge tests used exact two-sided donor-label permutations. BH q values use the original KINNEX and hybrid families.",
            "Component ranks compare absolute changes among all eligible genes in the indicated cell state. CRHBP usage P is post hoc.",
            "The pooled expression factor includes capture frequency for gene-only states. No displayed communication difference passed global BH 5%.",
        ]
        for i, text in enumerate(legend):
            p.text(32, 1148 + 15 * i, text, 9.45, report.SOFT)
    for ext in (".pdf", ".svg", ".png"):
        p.fig.savefig(stem.with_suffix(ext), dpi=240)
    p.fig.savefig(stem.with_name(stem.name + "_preview").with_suffix(".png"), dpi=90)
    report.plt.close(p.fig)
    return stem.with_suffix(".pdf")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ranked_interactions", type=Path)
    parser.add_argument("output_stem", type=Path)
    parser.add_argument(
        "--all-edges",
        action="store_true",
        help="Show leading changes from every assay, including gene-only edges",
    )
    parser.add_argument(
        "--per-assay",
        type=int,
        choices=[1, 2, 3],
        help="Connections per assay, default 3 for major isoform drivers and 2 for all edges",
    )
    args = parser.parse_args()
    ranked = c.table(args.ranked_interactions, low_memory=False)
    c.require(
        set(ranked.assay) == set(ASSAYS),
        "A pooled hybrid with all four assay classes is required",
    )
    c.require(
        not ranked.duplicated(["assay", "sender", "receiver", "interaction"]).any(),
        "Duplicate edge keys",
    )
    major = not args.all_edges
    limit = args.per_assay if args.per_assay is not None else (3 if major else 2)
    c.require(
        major or limit <= 2,
        "Use at most two connections per assay in the all-edge plot",
    )
    display = select_connections(ranked, limit, major)
    ranked["BH05"] = ranked.q.le(0.05)
    summary = (
        ranked.groupby("assay", sort=False)
        .agg(tested=("interaction", "size"), BH05=("BH05", "sum"))
        .reindex(ASSAYS)
        .reset_index()
    )
    output = args.output_stem
    output.parent.mkdir(exist_ok=True, parents=True)
    c.write(display, output.with_suffix(".tsv"))
    print(plot(display, summary, output, major, limit))


if __name__ == "__main__":
    main()
