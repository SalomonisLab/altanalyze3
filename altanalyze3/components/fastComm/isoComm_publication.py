"""Render standard isoComm publication figures from pinned analysis tables."""

import hashlib
import json
from pathlib import Path
import tempfile
import textwrap

import matplotlib
matplotlib.use("Agg")
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from ..visualization.figure5_style import figure5_font_context
from .donor_plot import draw_comparison
from .isoComm_publication_network import ASSAY, render_network


SCHEMA = "isocomm-publication-v1"


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def bar_axis(ax, row, source, kind, groups, labels):
    values = {group: source.loc[source.group.eq(group) & source.scored].sort_values("donor").score.to_numpy()
              for group in groups}
    if any(len(data) == 0 for data in values.values()):
        raise ValueError(f"Missing scored donor group in {row.panel_id}")
    if kind in ("edge", "component"):
        n_reference, n_case = (len(values[group]) for group in groups)
        mean_reference, mean_case = (values[group].mean() for group in groups)
        np.testing.assert_array_equal([n_reference, n_case], [row.n_reference, row.n_case])
        np.testing.assert_allclose([mean_reference, mean_case],
                                   [row.mean_reference, row.mean_case], rtol=1e-9, atol=1e-12)
    if kind == "component":
        title = row.state + "\n" + row.gene + " functional fraction"
        ylabel = "Functional fraction"
        foot = f"KINNEX  ·  Δ {row.delta:+.3g}"
    elif kind == "transcript":
        title = "\n".join(textwrap.wrap(row.title, width=25))
        ylabel = "Fraction of gene RNA"
        foot = "Within-gene isoform usage"
    else:
        title = row.sender + "\n→ " + row.receiver
        ylabel = "Predicted edge score"
        foot = ASSAY[row.assay] + f"  ·  Δ {row.delta:+.3g}"
        if np.isfinite(row.term):
            foot += f"\n{row.endpoint.title()} isoform Δ {row.term:+.3g}"
            if not row.term_direction_agrees:
                foot += " (opposes total)"
        else:
            foot += "\n" + row.context
    draw_comparison(ax, [values[group] for group in groups], labels, row.p,
                    ylabel=ylabel, fontsize=9)
    ax.tick_params(labelsize=9)
    ax.yaxis.label.set_fontsize(9)
    ax.yaxis.label.set_fontweight("bold")
    ax.set_title(title, fontsize=10.3, fontweight="bold", pad=9)
    ax.text(0, -.28, foot, transform=ax.transAxes, va="top", fontsize=7.6, color="black")


def _box_caption(notes):
    # Existing manifests may contain the former plot instructions in their captions.
    lines = []
    for note in notes:
        for prefix in ("Bars show cohort means. Each dot is an independent donor.",
                       "Bars: donor means; dots: independent donors.", "Bars: donor means; dots: donors."):
            note = note.removeprefix(prefix).strip()
        note = note.replace("Their bars", "Their scores")
        if note:
            lines.append(note)
    lines.append("Dots show donors. Boxes show medians and quartiles with 1.5 IQR whiskers. "
                 "* indicates raw P < 0.05. ns indicates P ≥ 0.05. Adjusted results remain in the source tables.")
    return "\n".join(textwrap.fill(line, width=99) for line in lines)


def render_bars(output, pages, donors, tables, groups, labels):
    metadata = {kind: frame.set_index("panel_id", drop=False, verify_integrity=True)
                for kind, frame in tables.items()}
    if not pd.api.types.is_bool_dtype(donors.scored) or not np.array_equal(
        donors.scored.to_numpy(), np.isfinite(donors.score)
    ):
        raise ValueError("Scored donor flags must match finite donor values")
    if donors.duplicated(["panel_id", "donor"]).any() or set(donors.group) != set(groups):
        raise ValueError("Duplicate or unexpected donor records")
    if donors.groupby("donor").group.nunique().gt(1).any():
        raise ValueError("A donor maps to more than one cohort")
    panel_ids = [panel["id"] for page in pages for panel in page["panels"]]
    if len(set(panel_ids)) != len(panel_ids) or set(panel_ids) != set(donors.panel_id):
        raise ValueError("Publication panels must cover the pinned donor table exactly")
    slugs = [page["slug"] for page in pages]
    if len(set(slugs)) != len(slugs) or any(Path(slug).name != slug or slug in ("", ".", "..") for slug in slugs):
        raise ValueError("Duplicate or invalid publication page filenames")
    with PdfPages(output/"target-interaction-bars-figure5-style.pdf") as pdf:
        for page in pages:
            panels = page["panels"]
            nrows = (len(panels) + 1) // 2
            caption = _box_caption(page["notes"])
            height_points = (4.5 + 2.1*nrows) * 72
            caption_points = len(caption.splitlines()) * 7.4 * 1.2
            caption_y = (caption_points + 12) / height_points
            axis_rows = nrows + 1.14*(nrows-1)
            required_bottom = ((caption_points + 52)/height_points + .28*.835/axis_rows) / (1+.28/axis_rows)
            bottom = max(.30 if nrows == 1 else (.195 if nrows <= 2 else .185), required_bottom)
            fig, axes = plt.subplots(nrows, 2, figsize=(6.3, 4.5 + 2.1*nrows), squeeze=False)
            fig.subplots_adjust(left=.14, right=.955, top=.835, bottom=bottom,
                                hspace=1.14, wspace=.32)
            fig.text(.5, .962, page["title"], ha="center", fontsize=15, weight="bold", color="black")
            fig.text(.5, .927, "\n".join(textwrap.wrap(page["subtitle"], width=68)),
                     ha="center", va="top", fontsize=9, color="black")
            for ax, panel in zip(axes.flat, panels):
                kind = panel["kind"]
                row = metadata[kind].loc[panel["id"]]
                bar_axis(ax, row, donors.loc[donors.panel_id.eq(panel["id"])], kind, groups, labels)
            for ax in list(axes.flat)[len(panels):]:
                ax.set_axis_off()
            legend = fig.text(.08, caption_y, caption, va="top", fontsize=7.4, color="black", linespacing=1.2)
            fig.canvas.draw()
            if legend.get_window_extent(fig.canvas.get_renderer()).y0 < 2:
                raise ValueError("Publication bar legend would be clipped")
            pdf.savefig(fig)
            fig.savefig(output/f"figure5-style-{page['slug']}.png", dpi=180)
            plt.close(fig)


def network_tables(drivers, styles, anchors, states):
    lead = drivers.loc[drivers["rank"].eq(1) & drivers.context.ne("IFNγ reference")]
    if lead.pair.duplicated().any() or lead.number.duplicated().any() or set(lead.pair) != set(styles.index):
        raise ValueError("Arrow styles must cover each displayed pair exactly")
    ordered = lead.set_index("pair").reindex(styles.index)
    for field in ["number", "sender", "receiver", "assay"]:
        if not ordered[field].eq(styles[field]).all():
            raise ValueError(f"Arrow-style {field} differs from frozen driver identity")
    stromal = lead.loc[lead.context.eq("Passing stromal association")].copy()
    scope = stromal.set_index("pair")
    if stromal.empty:
        # A valid study can have no assessable stromal contrasts. Render the
        # existing selected connections, without assigning them a stromal role.
        scope = lead.set_index("pair")
        groups = [(state, "sender", lead.loc[lead.sender.eq(state)].copy())
                  for state in sorted(scope.sender.unique())]
        return groups, scope
    if anchors is not None:
        if not set(anchors.pair).issubset(scope.index):
            raise ValueError("A display cutoff anchor is missing from the circular network")
        np.testing.assert_allclose(
            anchors.set_index("pair").magnitude,
            scope.loc[anchors.pair, "isoform_contribution"].abs(),
        )
        if scope.isoform_contribution.abs().lt(anchors.magnitude.min()).any():
            raise ValueError("Filtered circular network contains a lead below the registered cutoff")
    stromal["magnitude"] = stromal.isoform_contribution.abs()
    stromal.sort_values(["magnitude", "pair"], ascending=[False, True], inplace=True)
    groups = []
    for state in states:
        groups.append((state, "sender", stromal.loc[stromal.sender.eq(state)]))
        groups.append((state, "receiver", stromal.loc[stromal.receiver.eq(state) & ~stromal.sender.isin(states)]))
    assigned = pd.concat([rows for _, _, rows in groups]).pair
    if assigned.duplicated().any() or set(assigned) != set(scope.index):
        raise ValueError("A passing directed pair could not be assigned to the stromal panels")
    return groups, scope


def report(manifest, destination):
    """Validate the published roster and write both standard figures together."""
    config = json.loads(manifest.read_text())
    if config["schema"] != SCHEMA:
        raise ValueError("Unsupported isoComm publication manifest")
    files = {}
    for name, spec in config["inputs"].items():
        path = (manifest.parent / spec["path"]).resolve()
        if sha(path) != spec["sha256"]:
            raise ValueError(f"Changed isoComm publication input: {path}")
        files[name] = pd.read_csv(path, sep="\t")
    styles = files["arrow_styles"].set_index("pair", verify_integrity=True)
    drivers, anchors = files["drivers"], files.get("anchors")
    network = config["network"]
    groups, scope = network_tables(drivers, styles, anchors, network["stromal_states"])
    cohorts = tuple(config["cohorts"])
    labels = tuple(config["cohorts"].values())
    if len(cohorts) != 2:
        raise ValueError("A reference and case cohort are required")
    options = (labels, network["assay_label"], network["stromal_states"],
               network["coverage_note"], files.get("threshold_counts"))
    destination.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=destination.parent) as tmp:
        stage = Path(tmp)
        stage.chmod(0o770)
        with figure5_font_context():
            render_network(stage, groups, drivers, scope, network["gate"], styles, options, anchors,
                           network.get("unavailable_states"), network.get("groups_per_page"))
            render_bars(stage, config["pages"], files["bar_donors"],
                        {kind: files[f"bar_{kind}"] for kind in ("edge", "component", "transcript")},
                        cohorts, labels)
        summary = {
            "schema": SCHEMA,
            "input_manifest": sha(manifest),
            "font": {"family": "Arial", "pdf_fonttype": 42},
            "selected_pairs": len(scope[["sender", "receiver"]].drop_duplicates()),
            "stromal_pairs": len(scope.loc[
                scope.sender.isin(network["stromal_states"])
                | scope.receiver.isin(network["stromal_states"]),
                ["sender", "receiver"],
            ].drop_duplicates()),
            "donor_plot": {"summary": "box", "metric": "raw_p", "alpha": .05},
            "bar_pages": len(config["pages"]),
            "outputs": {p.name: sha(p) for p in sorted(stage.iterdir())},
        }
        (stage/"publication.json").write_text(json.dumps(summary, indent=2)+"\n")
        for path in stage.iterdir():
            path.replace(destination/path.name)
    return summary
