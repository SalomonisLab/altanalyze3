"""Publication plots for a validated isoComm run. All effects derived from the evidence tables."""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Circle, Rectangle, FancyArrowPatch

if __package__:
    from .isoComm import read, require, sha, save
    from .isoComm_evidence import validate_files, checked_edges
else:
    from isoComm import read, require, sha, save
    from isoComm_evidence import validate_files, checked_edges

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


def native_graph(p, out, data):
    payload = read(out / "payload.json")
    coords = {}
    labels = {
        "Intermediate Mono-2": "Intermediate\nMono-2",
        "Stromal Vascular": "Stromal\nVascular",
        "Transitional-B-1": "Transitional-B-1",
    }
    pos = [
        (550, 348),
        (500, 469),
        (411, 552),
        (300, 581),
        (188, 552),
        (96, 469),
        (78, 307),
        (107, 226),
        (182, 151),
        (300, 122),
        (411, 151),
        (500, 220),
    ]
    for i, item in enumerate(payload["elements"][:12]):
        k = item["data"]["label"]
        x, y = 300 + item["position"]["x"] * 0.76, 348 + item["position"]["y"] * 0.76
        coords[k] = (x, y)
        p.dot(x, y, 13, item["data"]["color"], "#8195ac", 0.95)
        p.text(*pos[i], labels.get(k, k), 10.3, INK, True, "center")
    loc = [0.35, 0.45, 0.46, 0.49, 0.35, 0.54, 0.47, 0.67, 0.52, 0.69, 0.43, 0.34]
    for i, r in enumerate(data.itertuples()):
        a, b = np.array(coords[r.sender]), np.array(coords[r.receiver])
        c = COLORS[r.direction]
        p.arrow(
            a,
            b,
            c,
            1.6 if r.direction == "shared" else 1 + 1.15 * abs(r.pair_delta),
            14,
        )
        x, y = a + (b - a) * loc[i]
        p.dot(x, y, 10, c, "white", 1.2)
        p.text(x, y, f"{r.arrow:02}", 8.7, "white", True, "center")
        if r.assessed_LRs:
            label_xy = {
                1: (200, 231),
                2: (240, 143),
                4: (521, 284),
                5: (246, 356),
                8: (365, 406),
                10: (497, 366),
                11: (422, 446),
                12: (255, 261),
            }
            p.text(
                *label_xy[r.arrow],
                r.component,
                9.7,
                c,
                True,
                "center",
                bbox=dict(boxstyle="round,pad=.14", fc="white", ec="none"),
            )
    for x, c, t in [
        (42, RED, "Higher in aged"),
        (208, BLUE, "Higher in young"),
        (385, GOLD, "Shared activity"),
    ]:
        p.arrow((x, 610), (x + 29, 610), c, 2.6)
        p.text(x + 38, 610, t, 10, INK, True)
    for i, (c, t) in enumerate(
        [
            (PURPLE, "Receiver  0"),
            ("#f7f7f7", "Balanced  0.5"),
            ("#008875", "Sender  1"),
        ]
    ):
        x = 53 + 166 * i
        p.dot(x, 637, 6, c, "#8195ac")
        p.text(x + 14, 637, t, 10, SOFT)


def arrow_list(p, data):
    p.text(
        598, 105, "B    Eight cell pairs have an assessable subunit", 13.4, INK, True
    )
    for x, t in [
        (600, "ID"),
        (639, "Ligand → receptor"),
        (822, "Subunit"),
        (935, "Δ pp"),
        (998, "Δ CPM"),
        (1076, "n  Y/A"),
        (1131, "LRs"),
    ]:
        p.text(x, 132, t, 9, SOFT, True)
    for i, r in enumerate(data.itertuples()):
        y = 158 + 34.5 * i
        c = COLORS[r.direction]
        ok = r.assessed_LRs > 0
        if not ok:
            p.rect(594, y - 16, 574, 33, "#f0f3f5")
        p.line(594, y - 17, 1168, y - 17)
        p.dot(608, y, 9.6, c)
        p.text(608, y, f"{r.arrow:02}", 8.4, "white", True, "center")
        a, b = (r.ligand, r.receptor) if ok else (r.anchor_ligand, r.anchor_receptor)
        p.text(639, y, a + " → " + b, 10, INK if ok else SOFT, ok)
        if ok:
            p.text(
                822,
                y,
                r.component + "  " + ("L" if r.role == "sender" else "R"),
                9.7,
                INK,
                True,
            )
            p.text(
                962,
                y,
                f"{r.shift_pp:+.1f}" + ("" if r.lodo_direction else "†"),
                10.6,
                GREEN if r.shift_pp > 0 else PURPLE,
                True,
                "right",
            )
            p.text(1038, y, f"{r.retained_cpm_delta:+.1f}", 10, INK, False, "right")
            p.text(
                1092,
                y,
                f"{r.n_detected_young:.0f}/{r.n_detected_aged:.0f}",
                10,
                INK,
                False,
                "center",
            )
        else:
            p.text(822, y, "Insufficient long-read coverage", 10, SOFT)
        p.text(1165, y, f"{r.assessed_LRs}/{r.native_LRs}", 9.6, SOFT, False, "right")
    p.line(594, 556, 1168, 556)
    p.text(
        596,
        577,
        "L = sender ligand     R = receiver subunit     † = sign sensitive to one donor",
        10,
        SOFT,
    )
    p.text(
        596,
        598,
        "Δ = aged minus young. Teal and purple numbers show increases and decreases.",
        10,
        SOFT,
    )
    p.text(
        596,
        619,
        "LRs = assessable / native interactions. Gray rows show the leading native pair only.",
        10,
        SOFT,
    )
    p.text(
        596,
        640,
        "The long-read estimate can oppose the direction of the gene-level arrow.",
        10.5,
        INK,
        True,
    )


def control_strip(p, out):
    d = frame(out, "controls.tsv")
    p.line(32, 659, 1168, 659)
    p.text(
        32,
        682,
        "C    Prespecified controls distinguish isoform usage from gene abundance",
        13.5,
        INK,
        True,
    )
    for i, (g, st, role, desc, detail) in enumerate(
        [
            (
                "PLSCR1",
                "Myeloid intermediate 2",
                "Response modifier",
                "318 aa reference vs 41 aa with NMD risk",
                "G-CSF response context, outside the LR score",
            ),
            (
                "LTB",
                "Pro-B-Early-cycling",
                "Ligand subunit",
                "77 aa form lacks the intact TNF domain",
                "LTA + LTB → LTBR absent from native candidates",
            ),
            (
                "FLT3",
                " + ",
                "Receptor",
                "739 aa form has an incomplete kinase domain",
                "Five HSC and MPP states pooled within donor",
            ),
        ]
    ):
        x = 32 + 383 * i
        a = d[(d.gene == g) & d.state.str.contains(st, regex=False)].iloc[0]
        p.rect(x, 701, 369, 158, "#f1f6f6")
        p.text(x + 13, 722, g, 15, INK, True)
        p.text(x + 355, 722, role, 10.1, GREEN, True, "right")
        p.text(x + 13, 744, st if i != 2 else "HSC / MPP pool", 11, INK, True)
        p.text(
            x + 355,
            744,
            f"n = {a.n_detected_young:.0f}/{a.n_detected_aged:.0f}  Y/A",
            10,
            SOFT,
            False,
            "right",
        )
        p.text(
            x + 13,
            768,
            f"MANE share   {a.mane_fraction_young:.1%}  →  {a.mane_fraction_aged:.1%}",
            11,
            INK,
            True,
        )
        p.text(
            x + 13,
            790,
            f"MANE CPM   {a.mane_cpm_young:.1f}  →  {a.mane_cpm_aged:.1f}      Total   {a.total_cpm_young:.1f}  →  {a.total_cpm_aged:.1f}",
            9.8,
        )
        p.text(x + 13, 815, desc, 10, SOFT)
        p.text(x + 13, 836, detail, 9.8, SOFT)


def overview(out):
    data = frame(out, "figure3_arrows.tsv")
    require(
        len(data) == 12 and (data.assessed_LRs > 0).sum() == 8,
        "Figure interpretation changed",
    )
    p = Page(
        "Isoform usage along age-associated bone marrow interactions",
        "Human marrow   /   Native Illumina fastComm network, 8 young and 6 aged donors     •     KINNEX transcript evidence, 4 young and 5 aged donors",
        1,
    )
    p.text(
        32, 105, "A    Native signaling differs by sender and receiver", 13.4, INK, True
    )
    native_graph(p, out, data)
    arrow_list(p, data)
    control_strip(p, out)
    p.legend(
        [
            "A   Arrows follow ligand to receptor. Width scales with the absolute summed native contrast for the top five pairs per direction. Node color encodes the outgoing fraction of displayed arrows.",
            "The 13,399 cross-lineage rows met the original two-sided moderated t test rule (BH within receiver ≤ 0.05, |Δ score| ≥ 0.1, ≥ 3 donors per arm). Gold marks recurrent high activity in both arms.",
            "B   Numbers link arrows to the largest absolute shift in the mean donor fraction of transcripts predicted to escape NMD and retain reference features. Positive donors per arm (Y/A) must each number ≥ 3.",
            "Changes are in percentage points (pp) and counts per million (CPM). Cohorts overlap partly. No donor matching, covariate adjustment or cross-assay rescaling was applied to the fractions.",
            "C   MANE Select is the reference transcript. Values run from young to aged. NMD denotes predicted nonsense-mediated decay. These are RNA-based hypotheses about protein availability.",
            "Pages 2–3 show the full screening distributions, donor-level controls and sensitivity. No fraction comparison passed global BH at 0.05. Native scores do not establish protein activity or causality.",
        ]
    )
    return p


def distribution(p, out, mode, y):
    x = frame(out, mode + "_annotated.tsv.gz")
    v = x.shift_pp.dropna()
    x0 = 860
    n, edges = np.histogram(v, bins=np.arange(-100, 105, 5))
    for i, h in enumerate(n):
        p.rect(
            x0 + i * 7,
            y - 25 * np.log1p(h) / np.log1p(max(n)),
            6,
            25 * np.log1p(h) / np.log1p(max(n)),
            PURPLE if edges[i] < 0 else GREEN,
        )
    p.line(x0, y, x0 + 280, y)
    for a, t in [(0, "−100"), (140, "0"), (280, "+100 pp")]:
        p.text(x0 + a, y + 8, t, 8, SOFT, False, "center")
    p.text(841, y - 17, f"All {len(x):,} native LRs", 9, INK, True, "right")
    p.text(841, y - 4, f"{len(x)-len(v):,} unavailable", 8.8, SOFT, False, "right")


def ranking(out):
    p = Page(
        "Which interactions have the largest predicted isoform shifts?",
        "Human marrow   /   Ranked discovery screen     •     Arrow color shows higher native activity in aged (red) or young (blue)     •     Bars show KINNEX transcript fractions",
        2,
    )
    for j, (mode, y0, title, sub) in enumerate(
        [
            (
                "marrow",
                108,
                "A    Stromal interactions have evidence on the hematopoietic side",
                "Illumina   •   1,094 of 1,567 passing stromal interactions have an assessable subunit.",
            ),
            (
                "kinnex",
                516,
                "B    The KINNEX network highlights pre-DC-2 CD44",
                "KINNEX   •   All 1,598 passing interactions have an assessable subunit. None involve the two stromal states.",
            ),
        ]
    ):
        data = frame(out, mode + "_selected.tsv")
        p.text(32, y0, title, 13, INK, True)
        p.text(32, y0 + 21, sub, 9.8, SOFT)
        distribution(p, out, mode, y0 + 12)
        for x, s in [
            (32, "Sender"),
            (182, "Receiver"),
            (312, "Ligand → receptor"),
            (497, "Subunit"),
            (611, "Δ share (pp)"),
            (760, "Δ CPM"),
            (832, "n  Y/A"),
            (897, "Reads  Y/A"),
            (998, "Exact P"),
            (1063, "BH q"),
            (1120, "Δ LR"),
        ]:
            p.text(x, y0 + 51, s, 9.2, SOFT, True)
        for i, r in enumerate(data.itertuples()):
            y = y0 + 79 + 30.6 * i
            p.line(32, y - 15, 1168, y - 15)
            c = RED if r.display_delta > 0 else BLUE
            p.text(32, y, r.sender_state, 9.9)
            p.arrow((142, y), (173, y), c, 2.1)
            p.text(182, y, r.receiver_state, 9.9)
            p.text(312, y, r.ligand + " → " + r.receptor, 9.9, INK, True)
            p.text(497, y, r.component + ("  L" if r.role == "sender" else "  R"), 9.7)
            v = r.shift_pp * 0.73
            col = GREEN if v > 0 else PURPLE
            p.rect(650 + min(0, v), y - 4, abs(v), 8, col)
            p.line(650, y - 14, 650, y + 14, "#a4b3bb")
            p.text(
                744,
                y,
                f"{r.shift_pp:+.1f}" + ("" if r.lodo_direction else "†"),
                10,
                col,
                True,
                "right",
            )
            p.text(
                798,
                y,
                format(
                    r.retained_cpm_delta,
                    "+.2f" if abs(r.retained_cpm_delta) < 1 else "+.1f",
                ),
                10,
                INK,
                False,
                "right",
            )
            p.text(
                846,
                y,
                f"{r.n_detected_young}/{r.n_detected_aged}",
                9.8,
                SOFT,
                False,
                "center",
            )
            p.text(
                922,
                y,
                f"{int(r.reads_young):,}/{int(r.reads_aged):,}",
                9.7,
                SOFT,
                False,
                "center",
            )
            p.text(1035, y, f"{r.fraction_exact_p:.3f}", 9.9, INK, False, "right")
            p.text(1093, y, f"{r.fraction_global_BH:.3f}", 9.9, SOFT, False, "right")
            p.text(1159, y, f"{r.display_delta:+.2f}", 10, c, True, "right")
    p.legend(
        [
            "A–B   Largest absolute shifts per distinct subunit and cell pair, up to ten per panel. The inset histograms show all measurable native candidates before display filters, one leading subunit per interaction,",
            "including null and opposite shifts (5 pp bins, log[1 + count]). Native two-sided moderated t test, BH within receiver ≤ 0.05, |Δ LR| ≥ 0.1, ≥ 3 donors per arm, cross-lineage. Δ LR = native reported contrast.",
            "Illumina (8 young, 6 aged) and KINNEX gene (3 young, 5 aged) use their original donors. Fractions use KINNEX (4 young, 5 aged). Counts show positive donors and gene reads in young/aged order.",
            "L = ligand, R = receptor. Bars show aged minus young donor mean percentage points (teal increase, purple decrease) for predicted non-NMD, reference-retaining RNA. Δ CPM is its abundance difference.",
            f"† Sign sensitive to one donor. Two-sided exact permutation of donor age labels without covariates, BH over {frame(out,'all_state_components.tsv.gz',usecols=['rankable']).rankable.sum():,} assessable state–gene contrasts. Each contrast requires ≥ 3 gene-positive donors per arm.",
            "Fractions are conditional on detection. Small read totals can inflate apparent shifts. Stromal predictions use only the opposing cell state. These data cannot establish altered binding or pathway activity.",
        ]
    )
    return p


def controls_page(out):
    p = Page(
        "PLSCR1 and LTB show different shifts in reference transcript usage",
        "KINNEX marrow   /   Individual donors and group means     •     Four young donors (blue) and five aged donors (red)     •     Reference transcript defined by MANE Select",
        3,
    )
    data = frame(out, "controls.tsv")
    raw = frame(out, "control_donors.tsv")
    events = frame(out, "control_splicing.tsv")
    p.text(
        32,
        106,
        "A    Reference share rises in three PLSCR1 populations and falls in cycling early pro-B cells for LTB",
        13.5,
        INK,
        True,
    )
    for x, label in [
        (32, "Gene"),
        (122, "State"),
        (300, "n  Y/A"),
        (360, "MANE share by donor"),
        (650, "Mean %  Y → A"),
        (780, "Δ MANE CPM"),
        (898, "Omit-one range"),
        (1040, "Δ total CPM"),
    ]:
        p.text(x, 141, label, 10, SOFT, True)
    for i in range(5):
        x = 356 + i * 65
        p.line(x, 163, x, 579)
        p.text(x, 159, f"{25*i}%", 8.8, SOFT, False, "center")
    data["order"] = data.gene.map({"PLSCR1": 0, "LTB": 1, "FLT3": 2})
    for i, r in enumerate(data.sort_values("order", kind="stable").itertuples()):
        y = 190 + 40.4 * i
        p.line(32, y - 20, 1168, y - 20)
        if i in (0, 3, 4):
            p.text(32, y, r.gene, 11.5, INK, True)
        p.text(
            122,
            y,
            r.state if "+" not in r.state else "Pooled HSC / MPP",
            10.2,
            INK,
            "+" in r.state,
        )
        p.text(
            317,
            y,
            f"{int(r.n_detected_young)}/{int(r.n_detected_aged)}",
            10,
            SOFT,
            False,
            "center",
        )
        sub = raw[(raw.gene == r.gene) & (raw.state == r.state)]
        for g, c, off in [("young", BLUE, -7), ("aged", RED, 7)]:
            v = sub.loc[sub.cohort == g, "mane_fraction"].dropna().values
            for k, t in enumerate(sorted(v)):
                p.dot(
                    356 + t * 260, y + off + ((k % 3) - 1) * 2.35, 3, c, "white", 0.55
                )
            xx = 356 + np.mean(v) * 260
            p.ax.plot([xx, xx], [y + off - 5.7, y + off + 5.7], lw=1.7, c=INK, zorder=6)
        p.text(
            655,
            y,
            f"{100*r.mane_fraction_young:.1f}  →  {100*r.mane_fraction_aged:.1f}",
            10.6,
            INK,
            True,
        )
        p.text(841, y, f"{r.mane_cpm_delta:+.2f}", 10.5, INK, True, "right")
        p.text(
            899,
            y,
            f"{r.mane_cpm_lodo_min:+.1f} to {r.mane_cpm_lodo_max:+.1f}",
            10,
            SOFT,
        )
        p.text(1100, y, f"{r.total_cpm_delta:+.1f}", 10.5, INK, False, "right")
    p.line(32, 578, 1168, 578)
    p.text(
        32,
        608,
        "B    The alternative transcripts differ in predicted NMD susceptibility and domain retention",
        13.5,
        INK,
        True,
    )
    for i, (g, name, ids, description, context) in enumerate(
        [
            (
                "PLSCR1",
                "G-CSF response modifier",
                "ENST00000342435   /   ENST00000463777",
                "318 aa vs 41 aa with NMD risk",
                "No direct ligand or receptor assignment.",
            ),
            (
                "LTB",
                "LTA + LTB → LTBR",
                "ENST00000429299   /   ENST00000446745",
                "244 aa vs 77 aa predicted to escape NMD",
                "Anchor retained. TNF domain incomplete.",
            ),
            (
                "FLT3",
                "FLT3LG → FLT3",
                "ENST00000241453   /   ENST00000380987",
                "993 aa vs 739 aa with NMD risk",
                "Kinase region incompletely represented.",
            ),
        ]
    ):
        x = 32 + 383 * i
        p.rect(x, 631, 370, 217, "#f1f6f6")
        p.text(x + 14, 655, g, 14, INK, True)
        p.text(x + 354, 655, name, 10.5, GREEN, True, "right")
        p.text(x + 14, 681, ids, 10.4)
        p.text(x + 14, 705, description, 10.6, INK, True)
        p.text(x + 14, 727, context, 10.3, SOFT)
        p.line(x + 14, 744, x + 356, 744, "#bfcece")
        match = events[events.Gene_Symbol == g]
        if i < 2:
            p.text(
                x + 14,
                762,
                "Archived splice events     /     adjusted P range",
                9.8,
                SOFT,
                True,
            )
            for j, (state, f) in enumerate(match.groupby("state", sort=False)):
                p.text(x + 14, 784 + j * 21, state, 10)
                p.text(
                    x + 354,
                    784 + j * 21,
                    f"{f.ebayesAdjPval.min():.3f} – {f.ebayesAdjPval.max():.3f}",
                    10,
                    INK,
                    True,
                    "right",
                )
        else:
            p.text(
                x + 14,
                763,
                "The pooled share falls as total RNA rises.",
                10.4,
                INK,
                True,
            )
            p.text(x + 14, 788, "The sign of the MANE CPM difference changes", 10)
            p.text(x + 14, 809, "when individual donors are omitted. No pooled", 10)
            p.text(x + 14, 830, "event test is assigned to this comparison.", 10)
    p.legend(
        [
            "A   Dots are donor MANE fractions conditional on detection (blue young, red aged). Black ticks mark arithmetic means. n counts gene-positive donors. The pooled row sums five states within each donor.",
            "CPM uses total library counts and includes zero expression. Δ = aged minus young. Ranges are minimum and maximum MANE CPM differences after omitting each donor in turn, not confidence intervals.",
            "B   Reference / alternative transcript IDs and predicted amino acid lengths. NMD = nonsense-mediated decay. Domain integrity uses exact reference sequence checks and archived genomic projections.",
            "The ranges summarize all archived covariate-model empirical Bayes adjusted P values for the indicated transcript pair within each state. They are event tests, separate from donor fraction comparisons.",
            "The three controls were specified from the prior analysis. PLSCR1 modifies response in experimental models. LTB requires partners absent as a complex from these candidate lists. Neither was added as an edge.",
            "Fractions use no covariates or donor matching. The difference in transcript abundance cannot establish altered translation, ligand assembly, receptor activation or causality.",
        ]
    )
    return p


def render(root):
    out = root / "isoforms"
    validate_files(out, "integrity.json")
    for m in ["marrow", "kinnex"]:
        checked_edges(root, m)
    z = frame(out, "all_state_components.tsv.gz")
    require(
        z.rankable.sum() == z.fraction_global_BH.count()
        and z.fraction_global_BH.min() > 0.05,
        "Update interpretation of fraction tests",
    )
    folder = root / "figures"
    folder.mkdir(exist_ok=True)
    with PdfPages(folder / "isoComm-aging.pdf") as pdf:
        for name, method in [
            ("network", overview),
            ("ranked", ranking),
            ("controls", controls_page),
            ("mechanisms", mechanisms),
        ]:
            method(out).save(folder, name, pdf)
    save(
        folder / "checksums.json",
        {
            f.name: sha(f)
            for f in folder.iterdir()
            if f.suffix in (".pdf", ".svg", ".png")
        },
    )


def mechanisms(out):
    p = Page(
        "Which transcript classes account for the shifts on the network?",
        "KINNEX marrow   /   Mean donor composition in young and aged groups     •     Numbered interactions correspond to the original network on page 1",
        4,
    )
    colors = [GREEN, "#8564aa", "#d08a32"]
    for i, t in enumerate(
        [
            "Reference features retained",
            "Reference sequence differs",
            "Predicted NMD risk",
        ]
    ):
        x = 33 + i * 267
        p.rect(x, 100, 15, 10, colors[i])
        p.text(x + 23, 105, t, 10.4, INK, True)
    p.text(1168, 105, "Each bar spans 100% of gene counts", 10, SOFT, False, "right")
    for x, t in [
        (32, "ID"),
        (78, "Gene and state"),
        (251, "Y/A"),
        (279, "Transcript composition"),
        (511, "Δ pp"),
        (568, "Leading alternative and predicted consequence"),
        (1001, "n  Y/A"),
        (1060, "Reads  Y/A"),
    ]:
        p.text(x, 140, t, 10, SOFT, True)
    d = frame(out, "figure3_arrows.tsv")
    rows = [(f"{r.arrow:02}", r) for r in d.itertuples() if r.assessed_LRs]
    for mode, tag in [("marrow", "S"), ("kinnex", "K")]:
        pick = frame(out, mode + "_selected.tsv")
        rows.append((tag, next(pick.itertuples())))
    for i, (tag, r) in enumerate(rows):
        y = 187 + 64 * i + (63 if i >= 8 else 0)
        if i == 8:
            p.line(32, y - 86, 1168, y - 86)
            p.text(
                32,
                y - 58,
                "The leading stromal (S) and KINNEX-only (K) contrasts both implicate altered non-NMD transcripts",
                12.4,
                INK,
                True,
            )
        p.line(32, y - 32, 1168, y - 32)
        p.dot(45, y, 11, COLORS[r.direction] if tag.isdigit() else INK)
        p.text(45, y, tag, 9, "white", True, "center")
        p.text(78, y - 9, r.component, 11.6, INK, True)
        p.text(78, y + 10, r.state, 10, SOFT)
        for g, dy in [("young", -9), ("aged", 9)]:
            p.text(254, y + dy, g[0].upper(), 9, SOFT, True)
            x = 277
            for k, c in zip(["retained", "changed", "risk"], colors):
                w = 211 * getattr(r, k + "_fraction_" + g)
                p.rect(x, y + dy - 6.5, w, 13, c)
                x += w
            require(abs(x - 488) < 0.001, "Unknown transcript mass on figure")
        p.text(539, y, f"{r.shift_pp:+.1f}", 11, INK, True, "right")
        p.text(568, y - 15, r.alternative_transcript, 10.3, INK, True)
        p.text(
            568,
            y + 1,
            f"{r.alternative_aa:.0f} aa    /    {r.alternative_nmd}    /    {r.alternative_tx_delta_pp:+.1f} pp",
            9.7,
            SOFT,
        )
        s = r.alternative_altered_or_unmatched_features
        if pd.isna(s):
            line = "All checked reference regions match"
        else:
            parts = s.replace("  ", " ").split(";")
            line = (
                "Differs at "
                + parts[0]
                + (
                    " and 1 other region"
                    if len(parts) == 2
                    else f" and {len(parts)-1} other regions" if len(parts) > 1 else ""
                )
            )
        p.text(568, y + 17, line, 9.6, SOFT)
        p.text(
            1020,
            y,
            f"{r.n_detected_young:.0f}/{r.n_detected_aged:.0f}",
            10,
            INK,
            False,
            "center",
        )
        p.text(
            1095,
            y,
            f"{r.reads_young:,.0f}/{r.reads_aged:,.0f}",
            10,
            INK,
            False,
            "center",
        )
    p.legend(
        [
            "Eight original arrows have an assessable ligand or receptor subunit. The two additional rows show the largest absolute shifts on page 2. Changes in isoform composition can accompany changes in RNA abundance.",
            "Y/A = young/aged. Each donor contributes one fraction per state and gene, conditional on detection. n and total gene reads are shown by group. Of 4 young and 5 aged donors, ≥ 3 per arm are required.",
            "Green denotes a predicted non-NMD product retaining reference features. Purple denotes other non-NMD products. Orange combines NMD and potential NMD calls regardless of sequence retention.",
            "Δ pp = aged minus young difference in mean green fraction. The alternative is the individual purple or orange transcript with largest absolute usage shift. Its own change is shown alongside amino acid length.",
            "The screen checks exact signal, transmembrane, intramembrane and domain sequences in order, or full sequence identity when unannotated. A difference can reflect truncation, substitution or an alternative start.",
            "No fraction test passed global BH at 0.05 in the two-sided donor permutation screen without covariates. Very low depth can produce large differences. Sequence divergence alone cannot establish loss of function.",
        ]
    )
    return p
