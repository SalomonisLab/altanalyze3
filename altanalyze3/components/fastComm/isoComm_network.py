"""Condition-specific and multi-interaction network summaries for isoComm."""

import sys, argparse, json, copy
from pathlib import Path
import pandas as pd, numpy as np

if __package__:
    from . import isoComm_mechanism as m
else:
    import isoComm_mechanism as m
c = m.c


def endpoints(d, mask=None):
    if mask is not None:
        d = copy.copy(d)
        use = mask[d.donors]
        d.x = d.x[use]
        d.x.sort_indices()
        d.states = d.states[use]
        d.donors = d.donors[use]
        d.depth = d.depth[use]
        d.present = d.present & mask[None, :, None]
        d.alpha, d.strata = m.fit_dispersion(d.x, d.groupcode, d.states)
    z, raw = d.channels("ordered")
    cache = {}
    l = []
    r = []
    for row in d.lr.itertuples():
        a, b = map(c.scoring.split_complex, [row.ligand, row.receptor])
        ligand = (
            "pathway" if row.interaction_class == "Non-protein Signaling" else "binding"
        )
        l.append(m.geometric([d.subunit(g, b, raw, z, ligand, cache)[0] for g in a]))
        r.append(
            m.geometric([d.subunit(g, a, raw, z, "receptor", cache)[0] for g in b])
        )
    return np.stack(l), np.stack(r), d.alpha, z["pathway"]


def summaries(e, out, metric="delta"):
    e = e.copy()
    e["association"] = e.ligand + " → " + e.receptor
    e["score_abs"] = abs(e[metric])
    keys = ["sender", "receiver", "source"]
    if "assay" in e:
        keys = ["assay"] + keys
    e["order_key"] = e.score_abs.round(12)
    rank = e.sort_values(
        ["order_key", "interaction", "sender", "receiver"],
        ascending=[False, True, True, True],
        kind="stable",
    )
    rank.drop(columns="order_key", inplace=True)
    rank["rank"] = rank.groupby(keys).cumcount() + 1
    c.write(rank[rank["rank"] <= 10], out / "drivers.tsv.gz")
    rank["positive"] = (rank[metric] > 1e-12).astype(int)
    rank["negative"] = (rank[metric] < -1e-12).astype(int)
    rank["significant"] = (rank.q <= 0.05) if "q" in rank else False
    summary = (
        rank.groupby(keys)
        .agg(
            tested=("interaction", "size"),
            mean=(metric, "mean"),
            mean_absolute=("score_abs", "mean"),
            positive=("positive", "sum"),
            negative=("negative", "sum"),
            BH05=("significant", "sum"),
        )
        .reset_index()
    )
    text = rank[rank["rank"] <= 3].copy()
    text["effect"] = text.association + " " + text[metric].map("{:+.4g}".format)
    summary = summary.merge(
        text.groupby(keys)
        .effect.agg(" | ".join)
        .rename("leading_interactions")
        .reset_index(),
        on=keys,
        validate="1:1",
    )
    c.require(summary.tested.sum() == len(e), "Lost associations")
    c.write(
        summary.sort_values("mean_absolute", ascending=False), out / "connections.tsv"
    )
    rank["program"] = rank.pathway.replace("", np.nan).fillna(rank.ligand)
    pg = (
        rank.groupby(keys + ["program"])
        .agg(
            tested=("interaction", "size"),
            mean=(metric, "mean"),
            mean_absolute=("score_abs", "mean"),
            driver=("association", "first"),
        )
        .reset_index()
    )
    c.write(pg, out / "pathways.tsv.gz")
    print(out, "interactions", len(e), "state/source groups", len(summary), flush=True)


def single(d, mask, out):
    out.mkdir(exist_ok=False, parents=True)
    l, r, alpha, resp = endpoints(d, mask)
    l = l[:, :, mask]
    r = r[:, :, mask]
    parts = []
    for q in range(len(l)):
        a = l[q]
        b = r[q]
        n = np.isfinite(a).astype(int) @ np.isfinite(b).astype(int).T
        i, j = np.nonzero(n >= 3)
        if len(i):
            x = a[i] * b[j]
            parts.append(
                pd.DataFrame(
                    dict(
                        interaction=q,
                        sender=d.v["states"][i],
                        receiver=d.v["states"][j],
                        donors=n[i, j],
                        activity=np.nanmean(x, axis=1),
                        sd=np.nanstd(x, axis=1, ddof=1),
                    )
                )
            )
    np.savez_compressed(
        out / "endpoints.npz",
        ligand=l,
        receptor=r,
        alpha=alpha,
        states=d.v["states"],
        donors=d.v["donors"][mask],
        pathway=resp[:, mask],
    )
    if not parts:
        c.save(out / "status.json", {"status": "no pairs with three matched donors"})
        return
    e = pd.concat(parts, ignore_index=True).merge(
        d.lr, on="interaction", how="left", validate="m:1"
    )
    c.write(e, out / "interactions.tsv.gz")
    summaries(e, out, "activity")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ["study", "baseline", "reference", "discovery", "output"]:
        p.add_argument(k, type=Path)
    p.add_argument("--condition")
    a = p.parse_args()
    meta = c.read(a.discovery / "frozen.json")
    c.require(
        meta["source"] == c.sha(m.__file__)
        and all(c.sha(a.discovery / k) == v for k, v in meta["files"].items()),
        "Discovery checksum",
    )
    d = m.Study(a.baseline, a.study, a.discovery, a.reference)
    groups = c.read(a.study)
    if a.condition:
        c.require(a.condition in groups["contrast"], "Unknown condition")
        single(
            d,
            np.array([groups["groups"][i] == a.condition for i in d.v["donors"]]),
            a.output,
        )
        return
    a.output.mkdir(exist_ok=False, parents=True)
    l, r, alpha, resp = endpoints(d)
    x = np.load(a.discovery / "donors.npz")
    c.require(
        np.allclose(l[d.ix, d.si] * r[d.ix, d.ri], x["score"], equal_nan=True),
        "Original edge discrepancy",
    )
    np.savez_compressed(
        a.output / "endpoints.npz",
        ligand=l,
        receptor=r,
        alpha=alpha,
        states=d.v["states"],
        donors=d.v["donors"],
        pathway=resp,
    )
    summaries(c.table(a.discovery / "edges.tsv.gz", low_memory=False), a.output)
    for name, mask in zip(groups["contrast"], [d.case, ~d.case]):
        single(d, mask, a.output / name)


if __name__ == "__main__":
    main()
