"""Rank the isoform-dependent contribution to frozen communication contrasts."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

if __package__:
    from . import isoComm_report as report
else:
    import isoComm_report as report

c = report.core
ASSAYS = ["ISO-ISO", "GE-ISO", "ISO-GE", "GE-GE"]
EDGE_FIELDS = [
    "interaction",
    "sender",
    "receiver",
    "source",
    "ligand",
    "receptor",
    "pathway",
]
COMPONENT_METRICS = {
    "pathway_delta": "Functional pathway score",
    "binding_delta": "Binding retention score",
    "receptor_delta": "Receptor function score",
    "soluble_delta": "Soluble product score",
    "inserted_ectodomain_delta": "Ectodomain insertion fraction",
    "secreted_product_delta": "Secreted product score",
}


def validate(run):
    meta = c.read(
        run / ("frozen.json" if (run / "frozen.json").is_file() else "results.json")
    )
    c.require(
        all(c.sha(run / name) == digest for name, digest in meta["files"].items()),
        f"Modified inputs in {run}",
    )
    return meta


def hybrid_effects(folder, *, one_arm_sensitivity=False):
    validate(folder)
    design = c.read(folder / "design.json")
    c.require(
        not design["by_gate"] and design["one_arm_sensitivity"] == one_arm_sensitivity,
        "Hybrid design does not match the declared pooled source mode",
    )
    pairs = c.table(folder / "pooled_pairs.tsv")
    prior = c.table(folder / "interactions.tsv")
    c.require(
        np.array_equal(pairs.pair, np.arange(len(pairs)))
        and np.array_equal(prior.interaction, np.arange(len(prior))),
        "Unexpected hybrid axes",
    )
    with np.load(folder / "pooled_scores.npz") as z:
        arrays = dict(z)
    with np.load(folder / "pooled_tests.npz") as z:
        tests = dict(z)
    states = pd.Index(arrays["states"])
    send = states.get_indexer(pairs.sender)
    receive = states.get_indexer(pairs.receiver)
    c.require(send.min() >= 0 and receive.min() >= 0, "Unknown cell state")
    case = arrays["case"]
    terms = np.empty((len(tests["p"]), 2))
    for start in range(0, len(terms), 50000):
        sl = slice(start, start + 50000)
        ix, pr = tests["interaction"][sl], tests["pair"][sl]
        left = arrays["ligand"][ix, send[pr]]
        right = arrays["receptor"][ix, receive[pr]]
        product = left * right
        observed = np.isfinite(product)
        c.require(
            np.array_equal(observed[:, case].sum(1), tests["n_case"][sl])
            and np.array_equal(observed[:, ~case].sum(1), tests["n_reference"][sl]),
            "Donor counts",
        )
        c.require(
            np.allclose(c.signed_effect(product, case), tests["delta"][sl], atol=1e-12),
            "Hybrid effect changed",
        )
        left[~observed] = right[~observed] = np.nan
        for side, (x, other) in enumerate(((left, right), (right, left))):
            terms[sl, side] = (
                c.signed_effect(x, case)
                * (np.nanmean(other[:, case], 1) + np.nanmean(other[:, ~case], 1))
                / 2
            )
    idx = tests["pair"]
    frame = pd.DataFrame(
        {
            k: tests[k]
            for k in ["interaction", "delta", "p", "q", "n_case", "n_reference",
                      "mean_case", "mean_reference"]
        }
    )
    for key in ["sender", "receiver", "assay"]:
        frame[key] = pairs[key].to_numpy()[idx]
    frame = frame.merge(prior, on="interaction", validate="m:1", how="left")
    frame["ligand_term"], frame["receptor_term"] = terms.T
    frame["covariation_term"] = frame.delta - frame.ligand_term - frame.receptor_term
    return frame


def rank_drivers(frame, min_share, max_q=None):
    """Measure the share of absolute decomposed change due to isoform endpoints."""
    frame = frame.copy()
    left, right = frame.ligand_term.to_numpy(), frame.receptor_term.to_numpy()
    covariation = frame.covariation_term.to_numpy()
    delta = frame.delta.to_numpy()
    c.require(
        np.allclose(delta, left + right + covariation, atol=1e-11),
        "Edge decomposition discrepancy",
    )
    iso_left = np.where(frame.assay.isin(["ISO-ISO", "ISO-GE"]), left, 0)
    iso_right = np.where(frame.assay.isin(["ISO-ISO", "GE-ISO"]), right, 0)
    effect = iso_left + iso_right
    denom = abs(left) + abs(right) + abs(covariation)
    frame["isoform_contribution"] = effect
    frame["isoform_share"] = np.divide(
        abs(effect), denom, out=np.zeros(len(denom)), where=denom > 1e-12
    )
    frame["major_driver"] = (
        (frame.isoform_share >= min_share) & (effect * delta > 0) & (abs(delta) > 1e-12)
    )
    if max_q is not None:
        frame["major_driver"] &= frame.q <= max_q
    frame["magnitude"] = abs(frame.isoform_contribution)
    frame.sort_values(
        ["assay", "magnitude", "interaction", "sender", "receiver"],
        ascending=[True, False, True, True, True],
        inplace=True,
    )
    frame["rank_in_assay"] = frame.groupby("assay").cumcount() + 1
    return frame


def ranked_components(iso, out):
    components = c.table(iso / "components.tsv.gz")
    fields = [
        "state",
        "gene",
        "n_reference",
        "n_case",
        "p",
        "q",
        "insertion_p",
        "insertion_q",
    ]
    if not set(COMPONENT_METRICS).issubset(components.columns):
        return
    for col in COMPONENT_METRICS:
        # All state-gene tests retained, including zeros and tied values.
        effect = abs(components[col].astype(float))
        components[col + "_rank_within_state"] = (
            effect.groupby(components.state)
            .rank(ascending=False, method="min")
            .astype(int)
        )
        components[col + "_rank_all_states"] = effect.rank(
            ascending=False, method="min"
        ).astype(int)
    fields += [
        col
        for key in COMPONENT_METRICS
        for col in [key, key + "_rank_within_state", key + "_rank_all_states"]
    ]
    c.write(components[fields], out)


def plot_major(frame, out, top, min_share, max_q):
    page = report.Page(
        "Isoform contributions to predicted communication changes",
        f"Aged minus young marrow   •   All tested ligand–receptor associations screened   •   Minimum isoform contribution {min_share:.0%}",
        1,
    )
    display_fields = [
        *EDGE_FIELDS,
        "assay",
        "delta",
        "q",
        "n_reference",
        "n_case",
        "isoform_contribution",
        "isoform_share",
    ]
    chosen = []
    for lane, assay in enumerate(ASSAYS[:3]):
        x = 32 + lane * 387
        name = {
            "ISO-ISO": "KINNEX → KINNEX",
            "GE-ISO": "Pooled short reads → KINNEX",
            "ISO-GE": "KINNEX → pooled short reads",
        }[assay]
        page.text(x, 115, name, 13, report.INK, True)
        view = frame[
            frame.assay.eq(assay) & frame.major_driver & frame.sender.ne(frame.receiver)
        ]
        view = view.drop_duplicates(["sender", "receiver"]).head(top)
        page.text(
            x, 144, f"{len(view)} displayed directed connections", 10, report.SOFT
        )
        if view.empty:
            page.text(
                x,
                193,
                "No eligible connections pass this display rule.",
                10,
                report.SOFT,
            )
        for i, row in enumerate(view.itertuples()):
            chosen.append({k: getattr(row, k) for k in display_fields})
            y = 176 + i * 97
            color = report.RED if row.delta > 0 else report.BLUE
            if i % 2 == 0:
                page.rect(x - 3, y - 10, 363, 88, "#edf3f4")
            cells = f"{row.sender} → {row.receiver}"
            page.text(
                x + 9, y + 5, cells, min(11.4, 486 / len(cells)), report.INK, True
            )
            page.arrow((x + 9, y + 25), (x + 345, y + 25), color, 2.3)
            pair = f"{row.ligand} → {row.receptor}"
            page.text(x + 9, y + 43, pair, min(10.4, 470 / len(pair)), report.INK, True)
            page.text(
                x + 9,
                y + 63,
                f"Isoform term {row.isoform_contribution:+.3g}    {row.isoform_share:.0%}    q {row.q:.3f}    Y/A {row.n_reference}/{row.n_case}",
                9.4,
                color,
            )
    rule = (
        f"Display additionally requires q ≤ {max_q:g}."
        if max_q is not None
        else "The default display ranks effects across the tested family, regardless of q."
    )
    page.legend(
        [
            "For every directed pair, the eligible association with the largest absolute isoform contribution is selected. Each assay is ranked in its own units.",
            "The isoform contribution sums the mean-shift terms for isoform endpoints. Share uses the absolute ligand, receptor and donor covariation terms as denominator.",
            "A major driver has the same sign as the whole contrast and meets the minimum contribution. Red indicates higher in aged. Blue indicates higher in young.",
            "Y/A are matched independent young and aged donors, with at least three in each group and no covariate adjustment.",
            "Two-sided exact donor-label P values and BH q values refer to the original communication tests. The plot creates no new tests.",
            rule
            + " A change in predicted functional composition does not establish signaling.",
        ]
    )
    with report.PdfPages(out / "major_isoform_drivers.pdf") as pdf:
        page.save(out, "major_isoform_drivers", pdf)
    c.write(pd.DataFrame(chosen, columns=display_fields), out / "displayed_edges.tsv")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("isoform_model", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--hybrid", type=Path, help="Primary pooled hybrid result directory"
    )
    parser.add_argument(
        "--min-isoform-share",
        type=float,
        default=0.5,
        help="Minimum fraction of absolute change attributable to isoform side terms",
    )
    parser.add_argument(
        "--max-q",
        type=float,
        help="Optional threshold using the original BH correction",
    )
    parser.add_argument(
        "--top",
        type=int,
        default=6,
        help="Maximum distinct directed pairs shown per assay, from 1 to 7",
    )
    args = parser.parse_args()
    c.require(
        0 < args.min_isoform_share <= 1 and 1 <= args.top <= 7,
        "Invalid display options",
    )
    c.require(args.max_q is None or 0 < args.max_q <= 1, "Invalid q threshold")
    iso = args.isoform_model
    validate(iso)
    whole = c.table(iso / "edges.tsv.gz", low_memory=False).assign(assay="ISO-ISO")
    if args.hybrid:
        whole = pd.concat([whole, hybrid_effects(args.hybrid)], ignore_index=True)
    out = args.output
    out.mkdir(exist_ok=False, parents=True)
    ranked = rank_drivers(whole, args.min_isoform_share, args.max_q)
    fields = EDGE_FIELDS + [
        "assay",
        "delta",
        "p",
        "q",
        "n_reference",
        "n_case",
        "ligand_term",
        "receptor_term",
        "covariation_term",
        "isoform_contribution",
        "isoform_share",
        "major_driver",
        "rank_in_assay",
    ]
    c.write(ranked[fields], out / "ranked_interactions.tsv.gz")
    ranked_components(iso, out / "ranked_components.tsv.gz")
    plot_major(ranked, out, args.top, args.min_isoform_share, args.max_q)
    summary = (
        ranked.groupby("assay")
        .agg(
            tested=("interaction", "size"),
            major=("major_driver", "sum"),
            minimum_q=("q", "min"),
        )
        .reset_index()
    )
    c.write(summary, out / "summary.tsv")
    c.save(
        out / "method.json",
        {
            "min_isoform_share": args.min_isoform_share,
            "max_q": args.max_q,
            "original_q_families": True,
            "source": c.sha(__file__),
        },
    )


if __name__ == "__main__":
    main()
