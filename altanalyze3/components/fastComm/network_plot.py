"""Shared fastComm pair-width scaling and static differential-network export."""

import json
import math

from ..visualization.figure5_style import figure5_font_context


def annotate_pair_visual_weights(pair_rows, scale=None):
    """Apply the cellHarmony fastComm width and opacity scale to ordered pairs.

    Without a fixed range, input order supplies the same secondary priority
    used by the native web renderer. With a range, scores alone set weights.
    """
    if not pair_rows:
        return []
    totals = [float(row.get("total_score", 0.0) or 0.0) for row in pair_rows]
    low, high = scale if scale is not None else (min(totals), max(totals))
    score_range = high - low
    count = len(totals)
    styled = []
    for i, (row, total) in enumerate(zip(pair_rows, totals)):
        rank = 1.0 if count == 1 else 1.0 - i / (count - 1)
        if scale is not None:
            norm = min(1.0, max(0.0, (total - low) / score_range)) if score_range > 1e-12 else 1.0
        elif score_range > 1e-12:
            norm = 0.8 * ((total - low) / score_range) + 0.2 * rank
        else:
            norm = rank
        styled.append({**row, "visual_norm": float(norm), "weight": 2.0 + 12.0 * norm,
                       "edge_opacity": 0.3 + 0.65 * norm})
    return styled


def draw_directional_arrow(ax, start, end, *, color, width, opacity,
                           shrink=(8, 8), linestyle="-", zorder=2):
    """Draw a straight fastComm arrow whose head scales with its shaft."""
    from matplotlib.patches import FancyArrowPatch
    arrow = FancyArrowPatch(
        start, end, arrowstyle="-|>", connectionstyle="arc3,rad=0",
        shrinkA=shrink[0], shrinkB=shrink[1], mutation_scale=9+1.5*width,
        linewidth=width, color=color, alpha=opacity, linestyle=linestyle,
        capstyle="butt", joinstyle="miter", zorder=zorder,
    )
    return ax.add_patch(arrow)


def _score_elements(path, effect_column):
    import pandas as pd
    data = pd.read_csv(path, sep="\t")
    keys = ["sender_state", "receiver_state"]
    if not set(keys+[effect_column]).issubset(data):
        raise ValueError(f"Network input must include sender_state, receiver_state and {effect_column}")
    if data[keys].isna().any().any():
        raise ValueError("Every differential score must identify both cell states")
    data[effect_column] = pd.to_numeric(data[effect_column], errors="raise")
    if not all(math.isfinite(value) for value in data[effect_column]):
        raise ValueError("Network effect scores must be finite")
    pairs = data.groupby(keys, as_index=False)[effect_column].sum()
    pairs["total_score"] = pairs[effect_column].abs()
    pairs.sort_values(["total_score", *keys], ascending=[False, True, True], inplace=True)
    states = sorted(set(pairs.sender_state)|set(pairs.receiver_state))
    elements = []
    for i,state in enumerate(states):
        angle = math.pi/2-2*math.pi*i/len(states)
        elements.append({"data":{"id":state,"label":state},
                         "position":{"x":math.cos(angle),"y":-math.sin(angle)}})
    for row in annotate_pair_visual_weights(pairs.to_dict("records")):
        delta = row[effect_column]
        elements.append({"data":{"source":row["sender_state"],"target":row["receiver_state"],
                                "edge_color":"#dc2626" if delta > 0 else "#2563eb" if delta < 0 else "#64748b",
                                "weight":row["weight"],"edge_opacity":row["edge_opacity"]}})
    return elements


@figure5_font_context()
def write_differential_network(output, *, scores=None, payload=None,
                               effect_column="delta_score", case="Case", control="Control"):
    """Export a previously selected differential TSV or a native fastComm payload."""
    import matplotlib as mpl
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.figure import Figure

    if (scores is None) == (payload is None):
        raise ValueError("Supply exactly one of scores and payload")
    document = json.loads(payload.read_text()) if payload else {}
    elements = document["elements"] if payload else _score_elements(scores, effect_column)
    nodes = {e["data"]["id"]:e for e in elements if "source" not in e["data"]}
    edges = [e["data"] for e in elements if "source" in e["data"]]
    if not nodes or not edges:
        raise ValueError("The differential network has no scored connections to display")
    if any(e["source"] not in nodes or e["target"] not in nodes for e in edges):
        raise ValueError("Network payload contains an edge with an unresolved endpoint")
    coords = {key:(node["position"]["x"], -node["position"]["y"]) for key,node in nodes.items()}
    extent = max(abs(v) for xy in coords.values() for v in xy) or 1
    cmap = LinearSegmentedColormap.from_list("fastcomm_role", ["#5e3c99", "#f7f7f7", "#018571"])
    fig = Figure(figsize=(10,9),facecolor="white")
    FigureCanvasAgg(fig)
    ax=fig.add_axes([.13,.20,.74,.73],aspect="equal")
    ax.set(xlim=(-1.32*extent,1.32*extent),ylim=(-1.28*extent,1.28*extent))
    ax.axis("off")
    for row in sorted(edges,key=lambda row: bool(not row.get("context_only"))):
        s,r=row["source"],row["target"]
        start,end=coords[s],coords[r]
        if s==r:
            dx=.065*extent
            start=(start[0]-dx,start[1]+dx)
            end=(end[0]+dx,end[1]+dx)
        draw_directional_arrow(ax,start,end,color=row["edge_color"],width=row["weight"],
                               opacity=row["edge_opacity"],shrink=(0,0) if s==r else (8,8))
    for key,node in nodes.items():
        x,y=coords[key]
        sent=sum(e["source"]==key for e in edges)
        received=sum(e["target"]==key for e in edges)
        color=node["data"].get("color") or (cmap(sent/(sent+received)) if sent+received else "#bdbdbd")
        ax.scatter(x,y,s=220,facecolor=color,edgecolor="#94a3b8",linewidth=1,zorder=4)
        side=-1 if x<0 else 1
        ax.annotate(node["data"]["label"],(x,y),xytext=(10*side,0),textcoords="offset points",
                    ha="left" if side>0 else "right",va="center",fontsize=11,zorder=5,annotation_clip=False)
    legend = document.get("communication_legend",{}).get("edges") or [
        {"label":f"Higher in {case}","color":"#dc2626"},
        {"label":f"Higher in {control}","color":"#2563eb"},
    ]
    bar=fig.add_axes([.18,.12,.49,.014])
    fig.colorbar(mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(0,1),cmap=cmap),cax=bar,
                 orientation="horizontal",ticks=[0,.5,1])
    bar.set_xticklabels(["Receiver","Balanced","Sender"])
    bar.set_title("Node role · fraction of displayed arrows outgoing",loc="left",fontsize=10)
    for i,item in enumerate(legend):
        fig.text(.18,.068-i*.023,"→  "+item["label"],fontsize=10,color=item["color"])
    fig.text(.51,.045,"Width and opacity reflect absolute summed change.",fontsize=9,color="#475569")
    fig.savefig(output,bbox_inches="tight")
