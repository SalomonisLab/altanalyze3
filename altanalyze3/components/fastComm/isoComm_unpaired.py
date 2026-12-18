"""Condition-level hybrid estimates retaining independently observed endpoints."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm
from ..visualization.figure5_style import figure5_font_context


def run(scores, edges, output):
    output.mkdir(parents=True, exist_ok=False)
    with np.load(scores) as saved:
        z = dict(saved)
    states = pd.Index(z["states"])
    case = z["case"]
    table = pd.read_csv(edges, sep="\t")
    records, donors = [], []
    for row in table.itertuples():
        left = z["ligand"][row.interaction, states.get_loc(row.sender)]
        right = z["receptor"][row.interaction, states.get_loc(row.receiver)]
        result = dict(panel_id=row.panel_id, sender=row.sender, receiver=row.receiver,
                      ligand=row.ligand, receptor=row.receptor, target=row.target)
        estimates = []
        variances = []
        for group, mask in [("young", ~case), ("aged", case)]:
            a, b = left[mask], right[mask]
            na, nb = np.isfinite(a).sum(), np.isfinite(b).sum()
            for role, vec in [("ligand",left),("receptor",right)]:
                for donor,value in zip(z["donors"][mask], vec[mask]):
                    donors.append(dict(panel_id=row.panel_id, group=group, role=role,
                                       donor=donor, value=value, observed=bool(np.isfinite(value))))
            result[group+"_ligand_n"], result[group+"_receptor_n"] = na, nb
            if min(na,nb)<2:
                estimates.append(np.nan); variances.append(np.nan)
                continue
            ma,mb=np.nanmean(a),np.nanmean(b)
            va,vb=np.nanvar(a,ddof=1)/na,np.nanvar(b,ddof=1)/nb
            both=np.isfinite(a)&np.isfinite(b)
            cov=(np.cov(a[both],b[both],ddof=1)[0,1]*both.sum()/(na*nb)
                 if both.sum()>1 else 0.)
            variance=max(0,mb*mb*va+ma*ma*vb+2*ma*mb*cov)
            estimates.append(ma*mb); variances.append(variance)
        result["mean_reference"],result["mean_case"]=estimates
        result["delta"]=estimates[1]-estimates[0]
        se=np.sqrt(sum(variances))
        result["se"]=se
        result["p"]=2*norm.sf(abs(result["delta"])/se) if se else float(result["delta"]==0)
        records.append(result)
    frame=pd.DataFrame(records)
    frame.to_csv(output/"condition_edges.tsv",sep="\t",index=False)
    pd.DataFrame(donors).to_csv(output/"endpoint_donors.tsv",sep="\t",index=False)
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    with figure5_font_context(), PdfPages(output/"condition_hybrid_bars.pdf") as pdf:
        for target, rows in frame.groupby("target",sort=False):
            fig,axs=plt.subplots(len(rows),1,figsize=(3.15,max(3,len(rows)*2.8)),squeeze=False)
            for ax,row in zip(axs.flat,rows.itertuples()):
                means=[row.mean_reference,row.mean_case]
                ax.bar([0,1],means,color="#eeeeee",edgecolor="black",width=.5)
                ax.set_xticks([0,1],["Young","Aged"])
                ax.set_title(f"{row.sender} → {row.receiver}",fontsize=9)
                ax.set_ylabel("Condition mean edge score")
                ax.spines[["top","right"]].set_visible(False)
                ax.grid(axis="y",color="#ddd",linewidth=.5)
                ax.set_axisbelow(True)
                ax.text(.01,.98,f"Endpoint donor counts Y/A\nL {row.young_ligand_n}/{row.aged_ligand_n}   R {row.young_receptor_n}/{row.aged_receptor_n}",
                        transform=ax.transAxes,va="top",fontsize=6)
            fig.suptitle(target,fontsize=11)
            fig.tight_layout(rect=(0,.05,1,.97))
            fig.text(.08,.015,"Each bar = mean ligand × mean receptor in the age group.\nIndependent endpoint observations contribute without pairing.",fontsize=6)
            pdf.savefig(fig);plt.close(fig)
    (output/"method.json").write_text(json.dumps(dict(
        estimand="condition mean ligand multiplied by condition mean receptor",
        uncertainty="delta-method sampling variance with covariance for donors observed on both sides",
        source_scores=str(scores), source_edges=str(edges),
        significance="normal approximation for selected comparisons; no genome-wide FDR claim",
        missing="all unavailable donor endpoints retained in endpoint_donors.tsv"),indent=2))
    return frame


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("scores",type=Path)
    p.add_argument("edges",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    run(a.scores,a.edges,a.output)

if __name__=="__main__":main()
