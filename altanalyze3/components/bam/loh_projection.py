"""Plot the SNP input space of an existing LOH classification.

The shared PCA is fitted to square-root-transformed allele fractions. Scores
only color the points. The allele-ratio panels use the signs recorded in
snv_selection.csv and display coverage on a separate axis.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def plot_loh_projection(
    alt, ref, predictions, selection, output_prefix, *, groups,
    group_col="stage", group_labels=None, title="LOH classification in SNP space",
    threshold=0.5,
):
    """Render PDF and PNG from the classifier inputs and its saved predictions.

    The allele matrices are indexed by cell with one column per SNP. The
    indexed SNP selection has the classifier's selected and spearman_rho
    columns. Predictions are indexed by cell and include group_col and loh_prob.
    Cells without SNP counts contribute to each group total.
    """
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from scipy.stats import spearmanr
    from sklearn.decomposition import PCA

    groups = tuple(groups)
    group_labels = groups if group_labels is None else tuple(group_labels)
    if len(groups) != 2 or len(set(groups)) != 2 or len(group_labels) != 2:
        raise ValueError("The LOH projection requires two distinct groups and two display labels.")
    if not (0 <= threshold <= 1):
        raise ValueError("The LOH cutoff must be between zero and one.")
    if any(not frame.index.is_unique for frame in (alt, ref, predictions, selection)):
        raise ValueError("Cell and SNP identifiers must be unique.")
    if not (alt.columns.is_unique and ref.columns.is_unique):
        raise ValueError("Allele matrix SNP identifiers must be unique.")
    if set(alt.index) != set(predictions.index) or set(ref.index) != set(predictions.index):
        raise ValueError("ALT, REF, and prediction cell rosters must match exactly.")

    selected = selection.loc[selection["selected"].eq(True), "spearman_rho"]
    if selected.empty or not np.isfinite(selected.to_numpy(dtype=float)).all():
        raise ValueError("The saved selection must contain SNPs with finite correlations.")
    features = alt.columns[alt.columns.isin(selected.index)]
    if set(features) != set(selected.index) or not features.isin(ref.columns).all():
        raise ValueError("ALT and REF must contain every selected SNP.")

    predictions = predictions.loc[alt.index]
    cells = predictions.loc[predictions[group_col].isin(groups)]
    if set(cells[group_col]) != set(groups) or not cells["loh_prob"].between(0, 1).all():
        raise ValueError("Both groups must have cells with valid LOH scores.")
    counts = [frame.loc[cells.index, features].to_numpy(dtype=float) for frame in (alt, ref)]
    for count in counts:
        if not np.isfinite(count).all() or np.any(count < 0) or np.any(count % 1):
            raise ValueError("Selected allele counts must be finite nonnegative integers.")
    alt_counts, ref_counts = counts
    depth = (alt_counts + ref_counts).sum(axis=1)
    has_counts = depth > 0
    if has_counts.sum() < 2:
        raise ValueError("At least two cells with SNP coverage are needed for PCA.")
    aligned = np.where(selected.loc[features].gt(0), alt_counts, ref_counts).sum(axis=1)
    allele_ratio = np.log2((aligned + 0.5) / (depth - aligned + 0.5))
    called = cells["loh_prob"].ge(threshold).to_numpy()

    feature_counts = np.concatenate([alt_counts[has_counts], ref_counts[has_counts]], axis=1)
    feature_counts = feature_counts.astype(np.float32)
    pca = PCA(n_components=2, svd_solver="randomized", random_state=21)
    pc = pca.fit_transform(np.sqrt(feature_counts / depth[has_counts, None]))
    if np.ptp(pc[:, 0]) > 0 and np.ptp(allele_ratio[has_counts]) > 0:
        if spearmanr(pc[:, 0], allele_ratio[has_counts]).statistic < 0:
            pc[:, 0] *= -1
    coordinates = np.full((len(cells), 2), np.nan)
    coordinates[has_counts] = pc
    explained = 100 * np.nan_to_num(pca.explained_variance_ratio_)
    order = np.random.default_rng(12011).permutation(len(cells))
    colors = {False: "#9bcdf0", True: "#d71920"}
    ink = "#20343e"
    cutoff = f"{threshold:.2f}"
    output_prefix = Path(output_prefix)
    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    paths = tuple(Path(f"{output_prefix}.{suffix}") for suffix in ("pdf", "png"))

    with plt.rc_context({"font.family": ["Arial", "DejaVu Sans"], "pdf.fonttype": 42, "font.size": 8}):
        fig = plt.figure(figsize=(10.8, 7.25), facecolor="white")

        def text(x, y, content, **kwargs):
            fig.text(x, y, content, color=ink, **kwargs)

        def points(axis, rows, x, y):
            # Draw the minority last so the majority does not obscure it.
            categories = sorted(
                (False, True), key=lambda group: np.sum(rows & (called == group)), reverse=True
            )
            for group in categories:
                indices = order[rows[order] & (called[order] == group)]
                axis.scatter(
                    x[indices], y[indices], color=colors[group], s=6.6, alpha=0.34,
                    linewidths=0, rasterized=True,
                )
            axis.spines[["top", "right"]].set_visible(False)
            axis.tick_params(length=2, pad=2)

        text(0.060, 0.945, title, fontsize=18, weight="bold")
        text(
            0.060, 0.908,
            f"Both specimens share the same axes. Each dot is one cell with counts at "
            f"one or more of the {len(features):,} classifier SNPs.",
            fontsize=9,
        )
        pca_xlim = (float(pc[:, 0].min()) - 0.025, float(pc[:, 0].max()) + 0.025)
        pca_ylim = (float(pc[:, 1].min()) - 0.025, float(pc[:, 1].max()) + 0.025)
        y_depth = np.log2(np.maximum(depth, 1))
        xmax = max(1, int(np.ceil(np.abs(allele_ratio[has_counts]).max())))
        ymax = max(1, int(np.ceil(y_depth.max())))
        ticks = list(range(0, ymax + 1, 2))
        missing = []
        for i, (group, label) in enumerate(zip(groups, group_labels)):
            stage_rows = cells[group_col].eq(group).to_numpy()
            rows = stage_rows & has_counts
            missing.append(int((stage_rows & ~has_counts).sum()))
            x = 0.090 + i * 0.466
            n = int(stage_rows.sum())
            n_positive = int((stage_rows & called).sum())
            text(x, 0.859, label, fontsize=12, weight="bold")
            text(
                x, 0.828,
                f"LOH score ≥ {cutoff} in {n_positive:,}/{n:,} cells ({n_positive/n:.1%})",
                fontsize=8.5,
            )
            axis = fig.add_axes([x, 0.561, 0.387, 0.236])
            points(axis, rows, coordinates[:, 0], coordinates[:, 1])
            axis.set(xlim=pca_xlim, ylim=pca_ylim, xlabel=f"PC 1 ({explained[0]:.1f}% variance)")
            if i == 0:
                axis.set_ylabel(f"PC 2 ({explained[1]:.1f}% variance)")
            else:
                axis.tick_params(labelleft=False)

            axis = fig.add_axes([x, 0.275, 0.387, 0.194])
            axis.axvline(0, color="#b5bfc5", lw=0.65, ls=":")
            points(axis, rows, allele_ratio, y_depth)
            axis.set(
                xlim=(-xmax, xmax), ylim=(-0.2, ymax + 0.2),
                xlabel="LOH-aligned / opposite allele counts (log2 ratio)",
            )
            axis.set_yticks(ticks, [str(2**t) for t in ticks])
            if i == 0:
                axis.set_ylabel("Total allele counts")
            else:
                axis.tick_params(labelleft=False)

        text(0.060, 0.502, "Allele balance and SNP coverage", fontsize=10, weight="bold")
        handles = [
            Line2D(
                [], [], marker="o", linestyle="none", markerfacecolor=colors[group],
                markeredgecolor="none", markersize=6, label=f"Archived score {sign} {cutoff}",
            )
            for group, sign in ((False, "<"), (True, "≥"))
        ]
        fig.legend(
            handles=handles, ncol=2, loc="lower left", bbox_to_anchor=(0.056, 0.155),
            frameon=False, fontsize=8.5,
        )
        text(0.060, 0.136, "PCA uses square-root-transformed within-cell REF and ALT fractions. "
             "One PCA is fitted on both specimens without using the scores.", fontsize=8)
        text(0.060, 0.107, "The lower plots pool alleles by the sign of each SNP’s archived "
             "correlation with the driver. A count of 0.5 is added to both sides of the ratio.", fontsize=8)
        text(0.060, 0.078, f"Cells with no model SNP counts remain in the reported totals "
             f"({missing[0]:,} left, {missing[1]:,} right).", fontsize=8)
        text(0.060, 0.049, "Colors show the saved RNA classifier scores. The projections "
             "describe model inputs and include any original training cells.", fontsize=8)
        for path in paths:
            fig.savefig(path, dpi=320)
        plt.close(fig)
    return paths


def plot_saved_loh_projection(matrix_dir, score_table, selection_table, output_prefix, **kwargs):
    """Read the standard LOH output files and project the selected SNPs."""
    matrix_dir = Path(matrix_dir)
    predictions = pd.read_csv(score_table, index_col="cell")
    selection = pd.read_csv(selection_table, index_col="snv_id")
    selected = selection.index[selection["selected"].eq(True)]
    if not len(selected):
        raise ValueError("The saved LOH selection contains no selected SNPs.")
    matrices = []
    for name in ("combined_alt.txt", "combined_ref.txt"):
        path = matrix_dir / name
        header = pd.read_csv(path, sep="\t", nrows=0).columns
        missing = selected.difference(header)
        if len(missing):
            raise ValueError(f"{path} is missing selected SNPs: {missing.tolist()}")
        matrices.append(pd.read_csv(path, sep="\t", usecols=[header[0], *selected], index_col=0))
    return plot_loh_projection(*matrices, predictions, selection, output_prefix, **kwargs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix-dir", type=Path, required=True)
    parser.add_argument("--scores", type=Path, required=True, help="Saved cell_loh_probabilities.csv")
    parser.add_argument("--selection", type=Path, required=True, help="Saved snv_selection.csv")
    parser.add_argument("--groups", nargs=2, required=True, help="Groups in display order")
    parser.add_argument("--labels", nargs=2, help="Optional names for the two displayed groups")
    parser.add_argument("--group-col", default="stage")
    parser.add_argument("--threshold", type=float, default=0.5)
    parser.add_argument("--title", default="LOH classification in SNP space")
    parser.add_argument("--output-prefix", type=Path, required=True)
    args = parser.parse_args()
    import matplotlib
    matplotlib.use("Agg")
    paths = plot_saved_loh_projection(
        args.matrix_dir, args.scores, args.selection, args.output_prefix, groups=args.groups,
        group_col=args.group_col, group_labels=args.labels, threshold=args.threshold,
        title=args.title,
    )
    for path in paths:
        print(path)


if __name__ == "__main__":
    main()
