"""Two-cohort donor score figures shared by fastComm and isoComm. No testing or ranking."""
from pathlib import Path
from types import SimpleNamespace
import textwrap

import numpy as np
import pandas as pd

from ..visualization.figure5_style import figure5_font_context
from ..visualization.psi_boxplot import draw_psi_axes

KEY = ["sender", "receiver", "ligand", "receptor"]
COLORS = ("#215CB1", "#C6312B")


def _format_p(p):
    return f"{p:.7f}" if 1e-6 <= p < 1e-4 else f"{p:.3g}"


def _positions(values, scale, width, height):
    """Keep scores fixed. Spread nearby donors horizontally in physical units."""
    size = min(8.2, width * .63 / max(1, len(values)))
    step = (size + .45) / width
    offsets = []
    for i, v in enumerate(values):
        possible = (sign * (j + .5) * step for j in range(len(values))
                    for sign in ((-1, 1) if i % 2 == 0 else (1, -1)))
        dx = next(offset for offset in possible if all(
            np.hypot((offset - prev)*width, (v-u)*height/scale) >= size + .05
            for prev, u in zip(offsets, values)))
        offsets.append(dx)
    return np.asarray(offsets), size


def draw_comparison(ax, data, labels, p, *, ylabel, ymax=None, alpha=.05, fontsize=14.2):
    """One dot per measured donor. A single star indicates raw P below alpha."""
    from matplotlib.colors import to_rgba

    groups = [np.asarray(v, dtype=float) for v in data]
    if len(groups) != 2 or len(labels) != 2 or not 0 < alpha <= 1:
        raise ValueError("Need two cohorts and 0 < alpha <= 1")
    if any(v.ndim != 1 or not len(v) or not np.isfinite(v).all() or v.min() < 0 for v in groups):
        raise ValueError("Each cohort needs finite nonnegative donor scores")
    tested = not pd.isna(p)
    if tested and not 0 <= p <= 1:
        raise ValueError("Expected a raw probability or a missing test")
    peak = max(v.max() for v in groups)
    auto_scale = ymax is None
    if auto_scale:
        ymax = peak * 1.42 if peak else 1.
    if not np.isfinite(ymax) or ymax <= 0 or peak > .81*ymax:
        raise ValueError("Increase the axis limit to leave room for the comparison bracket")
    args = SimpleNamespace(cohort_order=labels, labels=labels, show_clipped_points=False,
                           value_scale="score", ylabel=ylabel, ylabel_pad=5, y_min=0, y_max=ymax)
    draw_psi_axes(ax, args, None, None, [v.tolist() for v in groups], [], None,
                  summary="box", show_counts=False)
    w, h = ax.get_window_extent().size * 72 / ax.figure.dpi
    for i, (v, box, dots, color) in enumerate(zip(groups, ax.patches, ax.collections, COLORS), 1):
        box.set_facecolor(to_rgba(color, .105))
        box.set_linewidth(1.15)
        dx, size = _positions(v, ymax, w/2, h)
        dots.set_offsets(np.column_stack([i+dx, v]))
        dots.set_sizes([size**2])
        dots.set_facecolor(color)
        dots.set_edgecolor("none")
        dots.set_clip_on(False)
    ax.tick_params(labelsize=fontsize)
    ax.yaxis.label.set_fontsize(fontsize)
    if ymax < .01:
        ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0), useMathText=False)
        ax.yaxis.get_offset_text().set_fontsize(fontsize*.8)
    if tested:
        level = max(.804, peak/ymax + .085)
        ends = [v.max()/ymax + .042 for v in groups]
        transform = ax.get_xaxis_transform()
        ax.plot([1, 1, 2, 2], [ends[0], level, level, ends[1]], color="black",
                lw=1.05, transform=transform, clip_on=False)
        ax.text(1.5, level-.008 if p < alpha else level+.003, "*" if p < alpha else "ns", transform=transform,
                fontsize=fontsize*(1.18 if p < alpha else .86), ha="center", va="bottom")
        label = "p = " + _format_p(p)
    else:
        label = "p unavailable"
        level = .80
    # Keep grid lines out of the test label in auto-scaled publication panels.
    if auto_scale:
        for tick, line in zip(ax.get_yticks(), ax.get_ygridlines()):
            if tick > (level+.01)*ymax:
                line.set_visible(False)
    ax.text(1.5, level+.090, label, transform=ax.get_xaxis_transform(),
            fontsize=fontsize, ha="center", va="bottom", clip_on=False)


def read_comparisons(panels, donors, groups, edges=None):
    """Resolve all requested identities against summaries, counts and score means."""
    stats = pd.read_table(panels, float_precision="round_trip")
    obs = pd.read_table(donors, dtype={"donor": str}, float_precision="round_trip")
    if len(set(groups)) != 2 or set(obs.group) != set(groups):
        raise ValueError("Donor group identities do not match the contrast")
    if obs.duplicated(KEY+["donor"]).any() or obs.donor.isna().any() or obs.groupby("donor").group.nunique().gt(1).any():
        raise ValueError("Missing, duplicate or conflicting donor identifiers")
    if obs[KEY].isna().any().any() or stats[KEY].isna().any().any():
        raise ValueError("Missing interaction identity")
    table = stats.set_index(KEY)
    by_edge = obs.groupby(KEY, sort=False)
    if not table.index.is_unique or set(table.index) != set(by_edge.groups):
        raise ValueError("Incomplete or duplicated interaction identities")
    selected = [tuple(e) for e in edges] if edges is not None else list(table.index)
    if not selected or len(set(selected)) != len(selected):
        raise ValueError("Expected distinct interactions")
    result = []
    for key in selected:
        row = table.loc[key]
        records = by_edge.get_group(key)
        data = []
        for group in groups:
            values = records.loc[records.group.eq(group)].sort_values("donor").score.dropna().to_numpy()
            if len(values) != row[group+"_n"] or not len(values):
                raise ValueError(f"Donor count mismatch for {key} in {group}")
            np.testing.assert_allclose(values.mean(), row[group+"_mean"], rtol=1e-7, atol=1e-12)
            data.append(values)
        result.append((key, data, row.raw_p))
    return result


def plot_donors(panels, donors, output, *, groups=("young", "aged"), edges=None,
                ymax=None, alpha=.05, method="fastComm"):
    """Render in supplied table or request order, without selecting on P."""
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    items = read_comparisons(panels, donors, groups, edges)
    if ymax is not None and len(ymax) != len(items):
        raise ValueError("Supply one y limit per comparison or omit all limits")
    output = Path(output)
    if output.suffix.lower() != ".pdf":
        raise ValueError("Expected a PDF path")
    labels = [g[:1].upper()+g[1:] for g in groups]
    with figure5_font_context(**{"font.size": 10.4, "pdf.fonttype": 42, "ps.fonttype": 42}), PdfPages(output) as pdf:
        for start in range(0, len(items), 2):
            page = items[start:start+2]
            fig = plt.figure(figsize=(4.48*len(page), 4.43))
            try:
                for j, ((sender, receiver, ligand, receptor), data, p) in enumerate(page):
                    ax = fig.add_axes([(.198+j)/len(page), .218, .699/len(page), .60])
                    limit = None if ymax is None else ymax[start+j]
                    draw_comparison(ax, data, labels, p, ylabel=method+" score", ymax=limit, alpha=alpha)
                    if limit is not None:
                        ax.set_yticks(np.linspace(0, limit, 6))
                        if max(map(max, data)) > .72 * limit:
                            ax.get_ygridlines()[-1].set_visible(False)
                    ax.set_title(receiver, pad=26, weight="bold", fontsize=18.3)
                    caption = f"{sender}   {ligand} → {receptor}".replace("+", " + ")
                    fig.text((j+.521)/len(page), .061, caption if len(caption) < 36 else textwrap.fill(caption, width=34),
                             ha="center", va="center", weight="bold", fontsize=15.1)
                pdf.savefig(fig, transparent=True)
            finally:
                plt.close(fig)


def add_options(parser):
    parser.add_argument("--panels", type=Path, required=True)
    parser.add_argument("--donors", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--groups", nargs=2, default=["young", "aged"], metavar=("REFERENCE", "CASE"))
    parser.add_argument("--edge", nargs=4, action="append", metavar=("FROM", "TO", "LIGAND", "RECEPTOR"))
    parser.add_argument("--ymax", type=float, nargs="+")
    parser.add_argument("--alpha", type=float, default=.05, help="Star when raw P is below this value")


def render(args, method):
    plot_donors(args.panels, args.donors, args.output, groups=args.groups, edges=args.edge,
                ymax=args.ymax, alpha=args.alpha, method=method)
    return 0
