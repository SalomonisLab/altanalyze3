"""Render frozen functional results. No historical networks or control lists."""

import argparse, math
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Circle, Rectangle, FancyArrowPatch

if __package__:
    from . import isoComm_functional as core
else:
    import isoComm_functional as core
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyArrowPatch
from matplotlib import patheffects

INK = "#142839"
SOFT = "#415b6b"
RULE = "#d5e0e3"
GREEN = "#00786c"
PURPLE = "#603E92"
RED = "#c43e35"
BLUE = "#265bbc"
GOLD = "#996600"
COLORS = {"positive": RED, "negative": BLUE, "shared": GOLD}
W, H = 1200, 985
plt.rcParams.update(
    {"font.family": "DejaVu Sans", "pdf.fonttype": 42, "svg.fonttype": "none"}
)


class Page:
    def __init__(self, title, subtitle, num):
        self.fig = plt.figure(figsize=(W / 72, H / 72), facecolor="white")
        self.ax = self.fig.add_axes((0, 0, 1, 1), xlim=(0, W), ylim=(H, 0))
        self.ax.axis("off")
        self.text(32, 33, title, 21, INK, True)
        self.text(32, 61, subtitle, 11, SOFT)
        self.text(1166, 32, f"isoComm    /    {num:02}", 12, GREEN, True, "right")
        self.line(32, 79, 1168, 79, INK, 1.2)

    def text(self, x, y, s, size=10, c=INK, b=False, ha="left", **kw):
        return self.ax.text(
            x,
            y,
            s,
            ha=ha,
            va="center",
            fontsize=size,
            color=c,
            weight="bold" if b else "normal",
            zorder=7,
            **kw,
        )

    def line(self, x, y, u, v, c=RULE, w=0.7):
        self.ax.plot([x, u], [y, v], lw=w, color=c, zorder=1)

    def rect(self, x, y, w, h, c):
        self.ax.add_patch(
            Rectangle((x, y), w, h, facecolor=c, edgecolor="none", zorder=0)
        )

    def dot(self, x, y, r, c, ec="white", lw=0.6):
        self.ax.add_patch(Circle((x, y), r, fc=c, ec=ec, lw=lw, zorder=5))

    def arrow(self, start, end, color, width, margin=0):
        self.ax.add_patch(
            FancyArrowPatch(
                start,
                end,
                arrowstyle="-|>",
                mutation_scale=9 + width * 1.5,
                linewidth=width,
                shrinkA=margin,
                shrinkB=margin,
                capstyle="butt",
                joinstyle="miter",
                color=color,
                alpha=0.86,
                zorder=2,
            )
        )

    def legend(self, lines):
        self.line(32, 878, 1168, 878, INK, 1)
        for i, line in enumerate(lines):
            self.text(32, 893 + 15 * i, line, 9.45, SOFT)

    def save(self, folder, name, pdf):
        pdf.savefig(self.fig)
        for ext in ["svg", "pdf", "png"]:
            self.fig.savefig(folder / (name + "." + ext), dpi=240)
        self.fig.savefig(folder / (name + "_preview.png"), dpi=90)
        plt.close(self.fig)


def frame(out, name, **kw):
    return pd.read_csv(out / name, sep="\t", **kw)


def validate(root):
    src = root / "inventory"
    out = root / "discovery"
    meta = core.read(out / "frozen.json")
    inv = core.read(src / "inventory.json")
    core.require(
        meta["method"] == core.sha(core.__file__)
        and meta["source"] == core.sha(src / "inventory.json")
        and meta["study"] == inv["config"],
        "Snapshot mismatch",
    )
    for d, f in [(src, inv), (out, meta)]:
        for name, h in f["files"].items():
            core.require(core.sha(d / name) == h, "Changed file " + name)
    return meta


def support(root, e, v, scores):
    # A depth diagnostic only. It cannot affect scoring, multiplicity or ordering.
    states = pd.Index(v["states"])
    genes = pd.Index(v["genes"])
    depth = v["depth"]
    both = np.isfinite(scores["score"][e.edge.values])
    for role, col in [("ligand", "sender"), ("receptor", "receiver")]:
        cache = {
            g: depth[:, :, genes.get_indexer(g.split("+"))].min(2)
            for g in e[role].unique()
        }
        s = states.get_indexer(e[col])
        x = np.stack([cache[g] for g in e[role].unique()])
        d = x[pd.Index(e[role].unique()).get_indexer(e[role]), s]
        e[role + "_median"] = np.nanmedian(np.where(both, d, np.nan), axis=1)
        e[role + "_min"] = np.where(both, d, np.inf).min(axis=1)
    e["min_depth"] = e[["ligand_min", "receptor_min"]].min(1)
    core.require((e.min_depth > 0).all(), "Measured edge lacks support")
    return e


def layout(top):
    send = Counter(top.sender)
    recv = Counter(top.receiver)
    names = sorted(set(send) | set(recv))
    # Spread connected endpoints around the ring, independently of effect sign.
    n = len(names)
    order = [None] * n
    missing = set(names)

    def neighbors(k):
        return set(top.loc[top.sender == k, "receiver"]) | set(
            top.loc[top.receiver == k, "sender"]
        )

    for i in range(n):
        if order[i] is not None:
            continue
        first = min(missing, key=lambda k: (-len(neighbors(k)), k))
        order[i] = first
        missing.remove(first)
        for t in sorted(neighbors(first) & missing):
            j = min(
                [j for j in range(n) if order[j] is None],
                key=lambda j: abs(abs(j - i) - n / 2),
            )
            order[j] = t
            missing.remove(t)
    return order, send, recv


def network(p, top):
    order, send, recv = layout(top)
    pos = {}
    cmap = LinearSegmentedColormap.from_list("role", [PURPLE, "#eeeeee", GREEN])
    for i, state in enumerate(order):
        theta = -np.pi / 2 + 2 * np.pi * i / len(order)
        d = np.array([np.cos(theta), np.sin(theta)])
        x, y = pos[state] = np.array([306, 370]) + 201 * d
        ratio = send[state] / (send[state] + recv[state])
        p.dot(x, y, 12, cmap(float(ratio)), "#8ba0a9")
        x, y = pos[state] + 20 * d
        ha = "left" if d[0] > 0.28 else "right" if d[0] < -0.28 else "center"
        p.text(x, y, state, 9.5, INK, True, ha)
    occupied = []
    for j, r in enumerate(top.itertuples(), 1):
        a = pos[r.sender]
        b = pos[r.receiver]
        col = RED if r.delta > 0 else BLUE if r.delta < 0 else SOFT
        p.arrow(a, b, col, 1.1 + 2.7 * abs(r.delta), 13)
        pts = [a + t * (b - a) for t in [0.62, 0.38, 0.72, 0.28, 0.5, 0.8, 0.2]]
        score = lambda pt: min(
            [np.linalg.norm(pt - xy) for xy in occupied + list(pos.values())]
        )
        x, y = max(pts, key=score)
        occupied.append(np.array([x, y]))
        p.dot(x, y, 10, col, "white", 1)
        p.text(x, y, str(j), 9, "white", True, "center")
    for j, (label, c) in enumerate(
        [("Receiver", PURPLE), ("Balanced", "#eeeeee"), ("Sender", GREEN)]
    ):
        p.dot(124 + j * 141, 622, 6, c, "#98aab3")
        p.text(137 + j * 141, 622, label, 10, SOFT)
    for j, (lab, c) in enumerate(
        [
            ("Higher in " + top.attrs["case"], RED),
            ("Higher in " + top.attrs["ref"], BLUE),
        ]
    ):
        p.arrow((108 + j * 218, 650), (134 + j * 218, 650), c, 2.6)
        p.text(143 + j * 218, 650, lab, 10, INK, True)


def outline(meta, inv):
    case, ref = meta["contrast"]
    return f'{case.capitalize()} minus {ref}    /    {inv["n_donors"]} donors    •    {inv["n_states"]} states    •    {inv["n_pairs"]:,} annotated interactions    •    {meta["assessed"]:,} testable combinations of {meta["total"]:,}'


def overview(meta, inv, e, top, folder):
    case, ref = meta["contrast"]
    p = Page(
        "Predicted communication shifts from functional isoform usage",
        outline(meta, inv),
        1,
    )
    p.text(32, 106, "A    Largest shifts between distinct cell states", 13, INK, True)
    p.text(598, 106, "B    Leading interactions and donor support", 13, INK, True)
    top.attrs.update(case=case, ref=ref)
    network(p, top)
    for x, t in [
        (600, "ID"),
        (635, "Ligand → receptor"),
        (847, "Δ"),
        (904, "n  R/C"),
        (976, "Depth  L/R"),
        (1079, "P"),
        (1138, "q"),
    ]:
        p.text(x, 139, t, 9.5, SOFT, True)
    for i, r in enumerate(top.itertuples()):
        y = 171 + 47 * i
        c = RED if r.delta > 0 else BLUE if r.delta < 0 else SOFT
        p.line(595, y - 20, 1167, y - 20)
        p.dot(610, y, 10, c)
        p.text(610, y, str(i + 1), 9, "white", True, "center")
        pair = r.ligand + " → " + r.receptor
        p.text(635, y - 5, pair, min(11, 307 / max(len(pair), 1)), INK, True)
        p.text(635, y + 11, r.source + "   /   " + str(r.program), 8.8, SOFT)
        p.text(867, y, f"{r.delta:+.3f}", 10, c, True, "right")
        p.text(920, y, f"{r.n_reference}/{r.n_case}", 10, INK, False, "center")
        p.text(
            1004,
            y,
            f"{r.ligand_median:g}/{r.receptor_median:g}",
            10,
            INK,
            True,
            "center",
        )
        p.text(1100, y, f"{r.p:.3f}", 10, SOFT, False, "right")
        p.text(1161, y, f"{r.q:.3f}", 10, SOFT, False, "right")
    p.line(595, 622, 1167, 622)
    p.text(
        597,
        645,
        f"R/C = {ref}/{case} donors. Depth = median reads for each limiting subunit.",
        9.8,
        SOFT,
    )
    p.line(32, 676, 1168, 676)
    p.text(32, 702, "C    All tested effects", 12.2, INK, True)
    p.text(429, 702, "D    Read depth and effect size", 12.2, INK, True)
    p.text(840, 702, "E    Multiple testing", 12.2, INK, True)
    hist, edges = np.histogram(e.delta, bins=np.linspace(-1, 1, 81))
    for i, count in enumerate(hist):
        h = 102 * count / max(hist.max(), 1)
        p.rect(45 + i * 4.2, 827 - h, 4, h, BLUE if i < 40 else RED)
    p.line(44, 827, 383, 827)
    for x, t in [(45, "−1"), (213, "0"), (381, "+1")]:
        p.text(x, 841, t, 9, SOFT, False, "center")
    p.text(44, 739, f"Peak bin   {max(hist):,}", 9.5, SOFT)
    p.text(428, 730, "Min reads", 9, SOFT, True)
    p.text(510, 730, "Edges", 9, SOFT, True)
    p.text(600, 730, "Median |Δ|", 9, SOFT, True)
    p.text(748, 730, "95th pct.", 9, SOFT, True)
    bands = pd.cut(
        e.min_depth,
        [0, 1, 4, 9, 19, np.inf],
        labels=["1", "2–4", "5–9", "10–19", "≥20"],
    )
    for i, (label, sub) in enumerate(e.groupby(bands, observed=False)):
        y = 751 + i * 22
        p.text(429, y, label, 10, INK, True)
        p.text(510, y, f"{len(sub):,}", 10)
        if len(sub):
            val = sub.abs_delta.median()
            p.rect(597, y - 4, 90 * val * 3, 8, "#8dc7bf")
            p.text(683, y, f"{val:.3f}", 10, INK, False, "right")
            p.text(
                787, y, f"{sub.abs_delta.quantile(.95):.3f}", 10, INK, False, "right"
            )
    p.text(840, 750, f'{meta["edge_q05"]:,} / {len(e):,}', 19, INK, True)
    p.text(
        840, 777, f"edges at BH q ≤ 0.05    •    minimum q {e.q.min():.3f}", 10, SOFT
    )
    p.text(
        840,
        812,
        f"{int(top.min_depth.eq(1).sum())} of {len(top)} displayed pairs have at least one",
        11,
        INK,
        True,
    )
    p.text(840, 831, "subunit supported by one read in a donor.", 11, INK, True)
    p.legend(
        [
            "A–B   Arrows go from ligand to receptor. The ten distinct non-self pairs with largest absolute change are shown. Node color is outgoing fraction. Line width scales with |Δ|. Numbers link arrows to rows.",
            "For each donor, multiply the geometric means of eligible transcript fractions for the sender and receiver. Eligible RNA escapes predicted NMD and retains the checked reference protein features.",
            f"Δ = mean product in {case} minus {ref}. Each arm needs ≥ 3 donors with every subunit observed. NicheNet and CellChatDB links are database hypotheses. Neither gene-level abundance nor prior arrows enter the score.",
            "C–D   Histogram of every tested difference in 0.025 bins, including self interactions. Depth groups use the minimum reads across all matched donors and subunits. No read threshold was used to reorder the screen.",
            "E   Two-sided exact donor-label permutations without covariates. Benjamini–Hochberg correction across all assessable interaction and ordered state combinations. Missing evidence is unavailable, never assigned zero.",
            "Sparse counts can yield extreme fractions. The score estimates RNA composition under a reference-retention model. It does not measure protein abundance, binding, pathway activation or causality.",
        ]
    )
    return p


def structural(root, top, v, scores, meta):
    base = root / "inventory"
    obs = frame(base, "observations.tsv")
    obs["observation"] = np.arange(len(obs))
    tx = frame(base, "transcript_evidence.tsv.gz", keep_default_na=False)
    keep = set("+".join(top.ligand.tolist() + top.receptor.tolist()).split("+"))
    tx = tx[tx.gene.isin(keep)]
    blocks = []
    for b in pd.read_csv(
        base / "transcript_fractions.tsv.gz", sep="\t", chunksize=250000
    ):
        blocks.append(b[b.column.isin(tx.column)])
    fr = (
        pd.concat(blocks)
        .merge(obs, on="observation", validate="m:1")
        .merge(tx, on="column", validate="m:1")
    )
    rows = []
    case, ref = meta["contrast"]
    for i, r in enumerate(top.itertuples(), 1):
        donors = v["donors"][np.isfinite(scores["score"][r.edge])]
        for role, label, state in [
            ("L", r.ligand, r.sender),
            ("R", r.receptor, r.receiver),
        ]:
            for g in label.split("+"):
                a = fr[(fr.state == state) & (fr.gene == g) & fr.donor.isin(donors)]
                core.require(
                    a.donor.nunique() == len(donors)
                    and np.allclose(a.groupby("donor").fraction.sum(), 1),
                    "Incomplete transcript partition",
                )
                x = a.groupby(["column", "group"]).fraction.sum().unstack(fill_value=0)
                delta = x[case] / r.n_case - x[ref] / r.n_reference
                q = tx.set_index("column").loc[x.index].copy()
                q["tx_delta"] = delta
                q["tx_case"] = x[case] / r.n_case
                q["tx_reference"] = x[ref] / r.n_reference
                for k, val in dict(
                    arrow=i, edge=r.edge, role=role, state=state
                ).items():
                    q[k] = val
                for name, cls in [
                    ("retention", "retained"),
                    ("risk", "NMD risk"),
                    ("diff", "reference differs"),
                ]:
                    q[name + "_change"] = delta[q.proxy == cls].sum()
                rows.append(q.reset_index())
    return pd.concat(rows, ignore_index=True)


def mechanisms(meta, inv, e, top, scores, trans):
    case, ref = meta["contrast"]
    p = Page(
        "Donor variation, protein features and receiver responses",
        outline(meta, inv),
        2,
    )
    p.text(
        32,
        107,
        "A    Donor-level estimates and leading alternative transcripts",
        13,
        INK,
        True,
    )
    for x, s in [
        (33, "ID"),
        (69, "Sender → receiver"),
        (324, "Score by donor"),
        (547, "Omit-one Δ"),
        (688, "Subunit"),
        (810, "Alternative transcript   /   Δ share"),
    ]:
        p.text(x, 141, s, 9.5, SOFT, True)
    for x, t in [(326, "0"), (423, "0.5"), (520, "1")]:
        p.line(x, 166, x, 581)
        p.text(x, 157, t, 8, SOFT, False, "center")
    for i, r in enumerate(top.itertuples(), 1):
        y = 185 + (i - 1) * 41.7
        p.line(32, y - 20, 1168, y - 20)
        p.dot(42, y, 9, RED if r.delta > 0 else BLUE)
        p.text(42, y, str(i), 8.5, "white", True, "center")
        p.text(68, y - 7, r.sender + " → " + r.receiver, 10.2, INK, True)
        p.text(68, y + 8, r.ligand + " → " + r.receptor, 9.5, SOFT)
        for lab, c, off in [(ref, BLUE, -7), (case, RED, 7)]:
            vals = scores["score"][r.edge]
            vals = sorted(vals[np.isfinite(vals) & (scores["group"] == lab)])
            for j, t in enumerate(vals):
                p.dot(326 + t * 194, y + off + 3 * (j - (len(vals) - 1) / 2), 2.7, c)
            xx = 326 + 194 * np.mean(vals)
            p.ax.plot([xx, xx], [y + off - 5, y + off + 5], lw=1.35, c=INK, zorder=6)
        p.text(548, y, f"{r.omit_min:+.2f} to {r.omit_max:+.2f}", 10, INK, True)
        b = trans[trans.arrow == i]
        lead = b.loc[b.retention_change.abs().idxmax()]
        p.text(688, y - 7, lead.gene + "   " + lead.role, 10, INK, True)
        p.text(688, y + 8, f"{100*lead.retention_change:+.1f} pp retained", 9, SOFT)
        candidates = b[
            (b.gene == lead.gene) & (b.role == lead.role) & (b.proxy != "retained")
        ]
        if len(candidates):
            t = candidates.loc[candidates.tx_delta.abs().idxmax()]
            p.text(810, y - 7, t.transcript, 9.3, INK, True)
            p.text(1166, y - 7, f"{100*t.tx_delta:+.1f} pp", 9.3, SOFT, True, "right")
            desc = (
                t.altered_or_unmatched_features.split(";")[0].replace("  ", " ")
                or "checked regions intact"
            )
            text = f"{t.aa} aa   /   {t.nmd}   /   {desc}"
            p.text(810, y + 8, text, min(9.2, 600 / len(text)), SOFT)
        else:
            p.text(810, y, "No alternative observed", 9.5, SOFT)
    p.line(32, 584, 1168, 584)
    p.text(32, 607, "B    Decomposition of the change in donor means", 12, INK, True)
    p.text(636, 607, "C    Receiver response annotations", 12, INK, True)
    for x, s in [
        (32, "ID"),
        (86, "Ligand term"),
        (237, "Receptor term"),
        (391, "Covariation"),
        (531, "Total Δ"),
        (638, "Signature"),
        (745, "Measured"),
        (840, "Leading target"),
        (979, "Δ target"),
        (1092, "Target q"),
    ]:
        p.text(x, 636, s, 9.3, SOFT, True)
    for i, r in enumerate(top.itertuples(), 1):
        y = 656 + (i - 1) * 21.8
        p.text(37, y, str(i), 9.3, INK, True)
        for x, t in zip(
            [125, 282, 434], [r.ligand_term, r.receptor_term, r.covariation_term]
        ):
            p.line(x, y - 9, x, y + 9)
            p.rect(min(x, x + 38 * t), y - 3.5, abs(38 * t), 7, RED if t > 0 else BLUE)
            p.text(x + 44, y, f"{t:+.3f}", 9.6)
        p.text(531, y, f"{r.delta:+.3f}", 9.7, INK, True)
        if pd.notna(r.signature):
            p.text(638, y, str(r.signature), 9.7)
            p.text(751, y, f"{int(r.assessed)}/{int(r.targets)}", 9.7)
        else:
            p.text(638, y, "No signature", 9.2, SOFT)
        if pd.notna(r.leading_response):
            p.text(841, y, r.leading_response, 9.7, INK, True)
            p.text(982, y, f"{r.response_delta:+.3f}", 9.7)
            p.text(1100, y, f"{r.response_q:.3f}", 9.7)
    p.legend(
        [
            f"A   Same pairs as page 1. Each dot is a donor ({ref} blue, {case} red). Black ticks mark means. Omit-one ranges show sensitivity to removing one donor at a time. These are not confidence intervals.",
            "L = ligand, R = receptor. The listed subunit has the largest absolute retention shift in matched donors. The alternative has the largest absolute usage shift among its non-retained transcripts. pp = percentage points.",
            "aa = amino acids. NMD = nonsense-mediated decay. The first differing annotated region is shown. Sequence changes can be benign. Complete feature lists and transcript fractions accompany the graph.",
            "B   Ligand and receptor terms multiply the change in one endpoint by the midpoint of the other. The remainder is the change in their within-group covariation. Red increases and blue decreases sum to total Δ.",
            "C   Among up to 50 NicheNet targets, excluding direct components, the leading target has the largest absolute retention shift in its own eligible donors. Blank values lack coverage. Signatures do not change edge scores.",
            f'Targets use two-sided exact donor-label permutations and BH across {meta["component_tests"]:,} state–gene contrasts. Target usage cannot demonstrate pathway activation. Both layers are predictions from RNA.',
        ]
    )
    return p


def report(root):
    meta = validate(root)
    inv = core.read(root / "inventory/inventory.json")
    folder = root / "figures"
    folder.mkdir(exist_ok=True)
    v = dict(np.load(root / "inventory/measurements.npz"))
    scores = dict(np.load(root / "discovery/edge_donors.npz"))
    design = (
        frame(root / "inventory", "observations.tsv")
        .dropna()
        .set_index("donor")
        .group.iloc[:]
    )
    scores["group"] = np.array([design.loc[[k]].iloc[0] for k in scores["donors"]])
    e = frame(root / "discovery", "integrated.tsv.gz")
    core.require(
        len(e) == meta["assessed"] and np.array_equal(scores["donors"], v["donors"]),
        "Evidence roster",
    )
    if not len(e):
        core.save(
            folder / "status.json",
            dict(assessable=0, reason="No contrast meets donor support."),
        )
        return
    e = support(root, e, v, scores)
    core.write(
        e[
            [
                "edge",
                "ligand_min",
                "ligand_median",
                "receptor_min",
                "receptor_median",
                "min_depth",
            ]
        ],
        folder / "support.tsv.gz",
    )
    top = e[~e["self"]].drop_duplicates(["sender", "receiver"]).head(10).copy()
    if not len(top):
        core.save(
            folder / "status.json",
            dict(
                assessable=len(e), reason="Only self interactions meet donor support."
            ),
        )
        return
    top.insert(0, "arrow", np.arange(1, len(top) + 1))
    core.write(top, folder / "display.tsv")
    t = structural(root, top, v, scores, meta)
    core.write(t, folder / "display_transcripts.tsv")
    with PdfPages(folder / "isoComm.pdf") as pdf:
        overview(meta, inv, e, top, folder).save(folder, "network", pdf)
        mechanisms(meta, inv, e, top, scores, t).save(folder, "mechanisms", pdf)
    core.save(
        folder / "report.json",
        dict(
            frozen=core.sha(root / "discovery/frozen.json"),
            method=core.sha(__file__),
            files={
                p.name: core.sha(p)
                for p in folder.iterdir()
                if p.is_file() and p.name != "report.json"
            },
        ),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    report(parser.parse_args().root)


if __name__ == "__main__":
    main()
