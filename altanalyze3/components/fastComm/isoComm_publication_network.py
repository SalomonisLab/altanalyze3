"""The numbered isoComm circular differential and ranked driver pages."""

from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyArrowPatch
import matplotlib.pyplot as plt
import numpy as np

from .network_plot import draw_directional_arrow

INK, SOFT, RED, BLUE, GRAY = "#142a3b", "#4c6572", "#bc3c32", "#2355ae", "#6f7e85"
PURPLE, TEAL = "#5b388e", "#007a70"
ASSAY = {
    "ISO-ISO": "KINNEX → KINNEX",
    "GE-ISO": "Short reads → KINNEX",
    "ISO-GE": "KINNEX → short reads",
    "GE-GE": "Short reads → short reads",
}
GATE_NAME = {"share50": "50% isoform share", "share25": "25% isoform share",
             "share10": "10% isoform share", "any_isoform": "Any concordant isoform contribution",
             "all_scored": "All scored associations"}


def direction(value):
    return RED if value > 0 else BLUE if value < 0 else GRAY


def baseline(fig, drivers, table):
    rows = drivers.loc[drivers.context.eq("Original pooled overview") & drivers["rank"].eq(1)]
    if rows.empty:
        return
    for i,row in enumerate(rows.itertuples()):
        col,line = divmod(i,3)
        x=.044+col*.32
        y=.905-line*.0108
        fig.text(x,y,str(row.number),fontsize=8.5,color=direction(row.delta),weight="bold")
        fig.text(x+.018,y,row.sender+" → "+row.receiver,fontsize=8.5,color=INK)
        if table:
            fig.text(x+.018,y-.0039,row.ligand+" → "+row.receptor+f"  ·  isoform Δ {row.isoform_contribution:+.3g}",
                     fontsize=7.6,color=SOFT)
    fig.text(.043,.920,"Ranked 50% network connections",weight="bold",fontsize=11,color=INK)


def horizontal_labels(ax, look, stromal):
    for side in (-1, 1):
        side_names = [(state, point) for state, (_, point) in look.items()
                      if (point[0] >= 0) == (side == 1)]
        side_names.sort(key=lambda item: item[1][1])
        ys = [float(point[1]) for _, point in side_names]
        for i in range(1, len(ys)):
            ys[i] = max(ys[i], ys[i-1]+25)
        if ys and ys[-1] > 498:
            ys[-1] = 498
            for i in range(len(ys)-2,-1,-1):
                ys[i] = min(ys[i],ys[i+1]-25)
        for (state,point),y in zip(side_names,ys):
            circle_edge = np.sqrt(max(0, 470**2-y**2))
            x = side * (max(abs(point[0]), circle_edge) + (22 if state in stromal else 15))
            if abs(y-point[1]) > 5:
                ax.plot([point[0]+side*6,x-side*3],[point[1],y],color="#8998a1",lw=.65,zorder=5)
            ax.text(x,y,state,fontsize=18 if state in stromal else 15,weight="bold",color=INK,
                    ha="left" if side==1 else "right",va="center",zorder=9)


def circular_page(folder, drivers, scope, gate, pdf, styles, options, anchors=None, unavailable_states=None):
    comparison, assay_label, stromal_order, no_coverage, counts = options
    regular = drivers.loc[drivers["rank"].eq(1) & drivers.context.ne("IFNγ reference")].copy()
    stromal_pairs = set(regular.loc[regular.context.eq("Passing stromal association"), "pair"])
    expected_pairs = stromal_pairs if stromal_pairs else set(regular.pair)
    if expected_pairs != set(scope.index):
        raise ValueError("The circular network would omit a selected connection")
    special = drivers.loc[drivers.context.eq("IFNγ reference")].set_index("number")
    regular = regular.join(styles[["summed_isoform_delta","weight","edge_opacity"]],on="pair",validate="1:1")
    regular["scenario"] = regular.number.isin(special.index) if anchors is None else False
    regular.loc[regular.scenario,"summed_isoform_delta"] = regular.loc[regular.scenario,"number"].map(special.delta)
    regular.sort_values("number",inplace=True)
    unavailable = {row["state"]: row for row in (unavailable_states or [])}
    if set(unavailable) & (set(regular.sender) | set(regular.receiver)):
        raise ValueError("A state with displayed scored edges cannot be marked unavailable")
    states = sorted(set(regular.sender)|set(regular.receiver)|set(unavailable))
    stromal = [s for s in stromal_order if s in states]
    for i,state in enumerate(stromal):
        states.remove(state)
        states.insert(round(len(states)*.24*i),state)
    look = {}
    for i,state in enumerate(states):
        theta = np.pi/2 + .45 - 2*np.pi*i/len(states)
        look[state] = (theta, 470*np.array([np.cos(theta),np.sin(theta)]))
    nodes = np.array([look[state][1] for state in states])
    fig=plt.figure(figsize=(23,22))
    fig.text(.052,.957,f"A   {comparison[1]} versus {comparison[0]}",fontsize=27,weight="bold",color=INK)
    total=scope[["sender","receiver"]].drop_duplicates().shape[0]
    scope_label = "stromal pairs" if stromal_pairs else "cell-state pairs"
    rule = f"  ·  |Isoform Δ| ≥ {anchors.magnitude.min():.6g}" if anchors is not None else ""
    fig.text(.052,.932,
             f"{assay_label}  ·  {comparison[1]} minus {comparison[0]}  ·  {GATE_NAME[gate]}"
             f"{rule}  ·  {total} selected {scope_label}",
             fontsize=13,color=SOFT)
    ax=fig.add_axes([.073,.13,.854,.779])
    ax.set(xlim=(-733,733),ylim=(-600,600),aspect="equal")
    ax.axis("off")
    n_sent=regular.sender.value_counts()
    n_received=regular.receiver.value_counts()
    role=LinearSegmentedColormap.from_list("direction", [PURPLE,"#eeeeee",TEAL])
    for state,(theta,xy) in look.items():
        s,r=n_sent.get(state,0),n_received.get(state,0)
        color="#c5c5c5" if state in unavailable else role(s/(s+r))
        if state in stromal:
            ax.scatter(*xy,s=410,facecolor="white",edgecolor=INK,linewidth=1.45,zorder=5)
        ax.scatter(*xy,s=245 if state in stromal else 105,facecolor=color,edgecolor="#849aa6",
                   linewidth=.95,zorder=6)
    horizontal_labels(ax, look, stromal)

    totals=regular.groupby(["sender","receiver"],sort=False).size().to_dict()
    lines=[]
    for row in regular.itertuples():
        start=look[row.sender][1].copy()
        end=look[row.receiver][1].copy()
        delta=end-start
        if row.sender==row.receiver:
            # Parallel tangent to the state node, with both ends associated with that node.
            turn=np.array([-start[1],start[0]])/470
            outward=start/470
            start+=turn*10+outward*11
            end-=turn*10-outward*11
        else:
            norm=np.linalg.norm(delta)
            if totals.get((row.receiver,row.sender),0) or totals[(row.sender,row.receiver)]>1:
                bridge=np.array([-delta[1],delta[0]])/norm
                forward=regular.loc[regular.sender.eq(row.sender)&regular.receiver.eq(row.receiver),"number"].tolist()
                off=4.2+3.8*forward.index(row.number)
                start+=off*bridge
                end+=off*bridge
        lines.append((row,start,end))

    # Place the ID near the nonstromal endpoint and away from adjacent arrows.
    # For crowded shafts, use a short straight leader to a nearby free point.
    segments=np.array([[start,end] for _,start,end in lines])
    a,b=segments[:,0],segments[:,1]
    vectors=b-a
    length_sq=np.sum(vectors*vectors,axis=1)
    occupied=[]
    priorities=sorted(range(len(lines)),key=lambda i:(lines[i][0].number>11,length_sq[i]))
    for i in reversed(priorities):
        row,start,end=lines[i]
        color=direction(row.summed_isoform_delta)
        from_hub=row.sender in stromal
        to_hub=row.receiver in stromal
        width=1.5 if row.scenario else row.weight
        alpha=.75 if row.scenario else row.edge_opacity
        start_shrink=9 if from_hub else 6
        end_shrink=10 if to_hub else 7
        if row.sender==row.receiver:
            start_shrink=end_shrink=0
        draw_directional_arrow(ax,start,end,color=color,width=width,opacity=alpha,
                               shrink=(start_shrink,end_shrink),linestyle="--" if row.scenario else "-",
                               zorder=4 if row.number<=11 else 2)
        if to_hub and not row.scenario:
            # An extra head at the sparse end makes direction readable where many edges meet the same node.
            unit=end-start
            ax.add_patch(FancyArrowPatch(start+.065*unit,start+.15*unit,arrowstyle="-|>",
                                         connectionstyle="arc3,rad=0",shrinkA=0,shrinkB=0,
                                         mutation_scale=11+width,linewidth=0,facecolor=color,alpha=.81,zorder=3))
    for i in priorities:
        row,start,end=lines[i]
        delta=end-start
        norm=np.linalg.norm(delta)
        normal=np.array([-delta[1],delta[0]])/norm
        preferred=(.77 if row.sender in stromal else .23) if row.number>11 else .50
        portion=np.linspace(.15,.85,41)
        base=start+portion[:,None]*delta
        shift=np.array([0,8,-8,15,-15,23,-23])
        at = (base[None,:,:]+shift[:,None,None]*normal).reshape(-1,2)
        from_center=np.linalg.norm(at,axis=1)
        node_clear=np.linalg.norm(at[:,None,:]-nodes,axis=2).min(axis=1)
        if occupied:
            badge_clear=np.linalg.norm(at[:,None,:]-np.array(occupied),axis=2).min(axis=1)
        else:
            badge_clear=np.full(len(at),40.)
        u=np.clip(np.sum((at[:,None,:]-a)*vectors,axis=2)/length_sq,0,1)
        clearance=np.linalg.norm(at[:,None,:]-(a+u[:,:,None]*vectors),axis=2)
        clearance[:,i]=np.inf
        clearest=np.minimum(8,clearance.min(axis=1))
        # Keep ID circles off nodes and other IDs before optimizing distance to the shaft and other lines.
        okay=(node_clear>=13)&(badge_clear>=13)&(from_center<=474)
        merit=np.minimum(badge_clear,30)*.36+clearest*.66-8*np.abs(np.tile(portion,len(shift))-preferred)
        merit-=np.abs(np.repeat(shift,len(portion)))*.44
        merit-=1000*~okay
        idx=int(np.argmax(merit))
        point=at[idx]
        if not okay[idx]:
            raise ValueError(f"Unable to place a nonoverlapping identifier for edge {row.number}")
        occupied.append(point)
        color=direction(row.summed_isoform_delta)
        origin=base[idx%len(portion)]
        if np.linalg.norm(point-origin)>1:
            ax.plot([origin[0],point[0]],[origin[1],point[1]],color=color,linewidth=.55,zorder=7)
        ax.scatter(*point,s=130 if row.number>11 else 165,
                   facecolor="white" if row.scenario else color,
                   edgecolor=color if row.scenario else "white",linewidth=.85,zorder=8)
        ax.text(*point,str(row.number),fontsize=7.6 if row.number>11 else 9,weight="bold",
                ha="center",va="center",color=color if row.scenario else "white",zorder=9)

    fig.text(.055,.121,"●  Receiver",color=PURPLE,fontsize=12)
    fig.text(.169,.121,"●  Balanced",color=SOFT,fontsize=12)
    fig.text(.290,.121,"●  Sender",color=TEAL,fontsize=12)
    fig.text(.407,.121,f"→  Higher in {comparison[1]}",color=direction(1),fontsize=12)
    fig.text(.563,.121,f"→  Higher in {comparison[0]}",color=direction(-1),fontsize=12)
    if anchors is None and not special.empty:
        fig.text(.747,.121,"Dashed  ·  IFNγ references",color=SOFT,fontsize=12)
    else:
        handles = [
            plt.Line2D([0],[0],color=SOFT,alpha=opacity,lw=width,label=label)
            for width,opacity,label in [(2,.3,"Smaller"),(8,.625,"Intermediate"),(14,.95,"Larger")]
        ]
        fig.legend(handles=handles,title="|Summed isoform Δ| within assay and run",ncol=3,loc="center left",
                   bbox_to_anchor=(.68,.122),frameon=False,fontsize=10,title_fontsize=10)
    notes=[
        "Each cell state has one node. Node fill encodes the outgoing fraction of displayed arrows. Rings identify stromal nodes.",
        "Every displayed connection comes from the registered ranked interactions; numbers identify the same pairs on Page B.",
        "Arrow color uses the signed sum of retained isoform effects. Width and opacity use the absolute sum.",
        no_coverage,
    ]
    if unavailable:
        measured = "; ".join(
            f"{state} {row['n_case']}/{row['n_reference']}"
            for state, row in unavailable.items()
        )
        notes.append("Grey nodes: measured states with no displayed isoform-associated edge. Captured case/reference state donors: " + measured + ".")
    if anchors is not None:
        states = ", ".join(anchors.anchor_state)
        notes[1] = f"The cutoff is the weakest of the best eligible stromal edges incident to {states}."
        notes[2] = "Color shows the sign of the summed isoform effects. Width and opacity use fastComm's scale within each assay and run. Page B gives P and q."
    for i,note in enumerate(notes):
        fig.text(.055,.096-i*.015,note,fontsize=11,color=SOFT)
    pdf.savefig(fig)
    stem = "filtered-stromal" if anchors is not None else "all-stromal"
    fig.savefig(folder/f"{stem}-panel-a.png",dpi=150)
    fig.savefig(folder/f"{stem}-panel-a.pdf")
    plt.close(fig)


def group_block(ax, state, role, rows, drivers, styles):
    n = len(rows)
    ax.set(xlim=(0,1),ylim=(max(1,n)-.38,-1.3))
    ax.axis("off")
    if n == 0:
        ax.text(.02,-.63,state+" · no passing "+("outgoing" if role=="sender" else "incoming")+" connections",
                fontsize=10,color=SOFT)
        return
    header = state + (" sends" if role=="sender" else " receives") + f"  ·  {n} pair–assay rows"
    ax.text(.016,-.87,header,fontsize=13,weight="bold",color=INK)
    peer = "receiver" if role=="sender" else "sender"
    columns = (.022,.075,.34,.70,.80,.897)
    for x,txt in zip(columns,("ID","Partner and assay","Ranked ligand → receptor","Δ edge","Isoform Δ","Ref/Case  ·  P  ·  q")):
        ax.text(x,-.20,txt,fontsize=8.25,weight="bold",color=SOFT)
    for i,row in enumerate(rows.itertuples()):
        if i%2==0:
            ax.add_patch(plt.Rectangle((.012,i+.10),.978,.96,color="#edf3f4",lw=0))
        block = drivers.loc[drivers.number.eq(row.number)].sort_values("rank")
        peer_assay = ASSAY[row.assay]
        pair_effect = styles.loc[row.pair, "summed_isoform_delta"]
        ax.text(columns[0],i+.34,str(row.number),color=direction(pair_effect),fontsize=8.1,weight="bold")
        ax.text(columns[1],i+.34,getattr(row,peer),fontsize=8.25,weight="bold",color=INK)
        ax.text(columns[1],i+.60,peer_assay,fontsize=7.1,color=SOFT)
        ax.text(columns[1],i+.84,f"Σ iso Δ {pair_effect:+.3g} · {int(styles.loc[row.pair,'width_driver_count'])} terms",
                fontsize=6.9,color=SOFT)
        for j,driver in enumerate(block.itertuples()):
            y=i+.29+.26*j
            label=f"{driver.rank:>2}  {driver.ligand} → {driver.receptor}"
            if driver.context == "IFNγ reference":
                label += "  · IFNγ reference"
            p_text = f"{driver.p:.2g}" if np.isfinite(driver.p) else "NA"
            q_text = f"{driver.q:.2g}" if np.isfinite(driver.q) else "NA"
            cells=[label,f"{driver.delta:+.3g}",f"{driver.isoform_contribution:+.3g}",
                   f"{driver.n_reference}/{driver.n_case} · {p_text} · {q_text}"]
            for x,txt,c in zip(columns[2:],cells,
                               [INK,direction(driver.delta),direction(driver.isoform_contribution),SOFT]):
                ax.text(x,y,txt,fontsize=7.45,color=c)
    ax.set_ylim(n+.13,-1.25)

def render_network(folder, groups, drivers, scope, gate, styles, options, anchors=None, unavailable_states=None, group_page_size=None):
    comparison, assay_label, stromal_order, no_coverage, counts = options
    active = [g for g in groups if not g[2].empty]
    if group_page_size is not None:
        active = [(state, role, rows.iloc[start:start+8])
                  for state, role, rows in active
                  for start in range(0, len(rows), 8)]
    if len(active) < 1:
        raise ValueError("Choose a gate with at least one scored stromal connection")
    pairs = scope[["sender","receiver"]].drop_duplicates().shape[0]
    is_stromal = scope.context.eq("Passing stromal association").any()
    scope_label = "stromal" if is_stromal else "cell-state"
    stem = "filtered-stromal" if anchors is not None else "all-stromal"
    with PdfPages(folder/f"pooled-hybrid-{stem}-network.pdf") as pdf:
        circular_page(folder,drivers,scope,gate,pdf,styles,options,anchors,unavailable_states)
        if group_page_size is not None and group_page_size < 1:
            raise ValueError("Invalid number of state groups per score page")
        size = group_page_size or len(active)
        chunks = [active[i:i+size] for i in range(0, len(active), size)]
        drawn_pairs = []
        with PdfPages(folder/f"{stem}-panel-b.pdf") as table_pdf:
            for page_index, page_groups in enumerate(chunks, 1):
                half = (len(page_groups)+1)//2
                # Place outgoing and incoming for a stromal state in neighboring columns.
                tiles = [(group,i%2,i//2) for i,group in enumerate(page_groups)]
                sizes = [max(len(t[0][2]) for t in tiles if t[2]==i) for i in range(half)]
                height = max(16,sum(sizes)*.37+4.9)
                width = 24
                fig=plt.figure(figsize=(width,height))
                label="B"
                title=f"Ranked drivers: {comparison[1]} versus {comparison[0]}"
                fig.text(.043,.969,f"{label}   {title}  ·  {page_index}/{len(chunks)}",fontsize=25,weight="bold",color=INK)
                rule = f"  ·  |Isoform Δ| ≥ {anchors.magnitude.min():.6g}" if anchors is not None else ""
                fig.text(.043,.943,f"{assay_label}  ·  {comparison[1]} minus {comparison[0]}  ·  {GATE_NAME[gate]}{rule}  ·  {pairs} directed {scope_label} pairs",
                         fontsize=12,color=SOFT)
                baseline(fig,drivers,True)
                top=.862
                available=.788-.016*(half-1)
                for i,n in enumerate(sizes):
                    fraction=available*n/sum(sizes)
                    for (state,role,rows),col,index in tiles:
                        if index!=i:continue
                        ax=fig.add_axes([.043+col*.47,top-fraction,.447,fraction])
                        group_block(ax,state,role,rows,drivers,styles)
                        drawn_pairs.extend(rows.pair.tolist())
                    top-=fraction+.016
                count_text=f"All {len(scope):,} selected {scope_label} pair–assay rows are drawn across the B pages. {no_coverage}"
                notes = [
                    count_text,
                    "Solid arrow direction and style use the signed sum of isoform effects across retained distinct ligand–receptor interactions.",
                    "Each ID refers to its registered cell-state pair and the original ranked molecular associations.",
                    "At directional gates, isoform and total changes must agree. B shows the top two distinct ligand–receptor associations per pair and assay.",
                    "Ref/Case counts matched reference/case donors. Exact donor-label P and BH q are from the frozen screens.",
                    "Complete scored families remain in the registered source tables. This display adds no statistical tests.",
                ]
                if counts is not None:
                    compare = counts.loc[counts.gate.eq(gate)].set_index("scope").directed_pairs
                    notes[-1] = (f"At this gate, stromal-only relaxation yields {compare['global with stromal-only relaxation']:,} "
                                 f"directed pairs across the hybrid. Global relaxation yields {compare['global']:,} pairs.")
                if anchors is not None:
                    amounts = "  ·  ".join(f"{a.anchor_state} {a.magnitude:.6g}" for a in anchors.itertuples())
                    notes[1] = f"Anchor maximum |isoform Δ| scores  ·  {amounts}"
                    notes[2] = "Every ID uses the same summed-effect rule; reference associations appear only when registered in the input data."
                    notes[-1] = "The magnitude cutoff applies equally to all displayed pair leads. The full 10% results remain available for comparison."
                for i,line in enumerate(notes):
                    fig.text(.043,.058-i*.0078,line,fontsize=9.7,color=SOFT)
                pdf.savefig(fig)
                table_pdf.savefig(fig)
                fig.savefig(folder/f"{stem}-panel-b-page-{page_index:02}.png",dpi=125)
                if page_index == 1:
                    fig.savefig(folder/f"{stem}-panel-b.png",dpi=125)
                plt.close(fig)
        if len(drawn_pairs) != len(set(drawn_pairs)) or set(drawn_pairs) != set(scope.index):
            raise ValueError("Paginated score pages must cover every selected pair exactly once")
        
        
