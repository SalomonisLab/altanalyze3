"""Donor-matched isoComm with pooled short-read captures for expression-only states."""

from pathlib import Path
import argparse
import math
import multiprocessing as mp
import numpy as np
import pandas as pd

if __package__:
    from . import isoComm_network as n
else:
    import isoComm_network as n
c = n.c
check = c.require
_EXACT_TESTS = c.tests


def state_modes(flags, case, reference, routing):
    counts = flags[[case, reference]]
    check((counts >= 0).all().all(), "Invalid state donor counts")
    if routing == "coverage":
        return np.where(counts.min(axis=1) >= 3, "ISO", "GE")
    check(routing == "presence", "Unknown state-routing policy")
    return np.where(counts.sum(axis=1) == 0, "GE",
                    np.where(counts.min(axis=1) > 0, "ISO", "one_arm_ISO"))


def exact_rows(args):
    """Keep unsupported exact designs unavailable; never replace their test.

    The core exact-enumeration gate is unchanged. Its design limit is also
    checked here before dispatch, so a larger cohort can retain every score
    while withholding unsupported P values and the dependent global BH family.
    """
    x, case = args
    finite = np.isfinite(x)
    na, nb = finite[:, case].sum(1), finite[:, ~case].sum(1)
    check(((na >= 3) & (nb >= 3)).all(), "Group coverage")
    supported = np.array([math.comb(int(a+b), int(a)) <= 2000000
                          for a, b in zip(na, nb)])
    if supported.all():
        return _EXACT_TESTS(x, case)
    result = pd.DataFrame(dict(
        n_case=na, n_reference=nb,
        mean_case=np.nanmean(x[:, case], 1),
        mean_reference=np.nanmean(x[:, ~case], 1),
        delta=c.signed_effect(x, case),
        p=np.full(len(x), np.nan),
        omit_min=np.full(len(x), np.nan),
        omit_max=np.full(len(x), np.nan),
        stable=pd.array([pd.NA] * len(x), dtype="boolean"),
    ))
    if supported.any():
        known = _EXACT_TESTS(x[supported], case)
        for column in known:
            result.loc[supported, column] = known[column].to_numpy()
    return result


def assemble(root, study, iso, discovery, expanded, out, routing="presence"):
    inv = root / "inventory"
    meta = c.read(inv / "inventory.json")
    check(
        meta["config"] == c.sha(study)
        and all(c.sha(inv / k) == v for k, v in meta["files"].items()),
        "inventory",
    )
    frozen = c.read(discovery / "frozen.json")
    check(
        frozen["source"] == c.sha(n.m.__file__)
        and all(c.sha(discovery / k) == v for k, v in frozen["files"].items()),
        "mechanism",
    )
    lr = c.table(inv / "interactions.tsv")
    check(np.array_equal(lr.interaction, np.arange(len(lr))), "LR order")
    z = np.load(iso / "endpoints.npz")
    left, right = z["ligand"], z["receptor"]
    old = c.table(discovery / "edges.tsv.gz", low_memory=False)
    donors = z["donors"]
    states = z["states"]
    si = pd.Index(states)
    dm = np.load(discovery / "donors.npz")
    check(
        np.array_equal(donors, dm["donors"]) and np.array_equal(dm["edge"], old.edge),
        "donor axis",
    )
    check(set(old.sender) | set(old.receiver) <= set(states), "state axis")
    check(
        np.allclose(
            left[old.interaction, si.get_indexer(old.sender)]
            * right[old.interaction, si.get_indexer(old.receiver)],
            dm["score"],
            equal_nan=True,
        ),
        "iso replay",
    )
    design = c.read(study)
    groups = design["groups"].copy()
    case, ref = design["contrast"]
    obs = c.table(inv / "observations.tsv")
    count = (
        obs[obs.group != ""].groupby(["state", "group"]).size().unstack(fill_value=0)
    )
    check(set(count.index) == set(states) and set(groups) == set(donors), "iso axes")
    base = expanded / "fastcomm/aged_vs_young"
    info = c.read(base / "INPUTS_VALIDATED.json")
    t = c.table(expanded / "coverage.tsv")
    check(
        t.equals(c.table(base / "ALL_LIBRARY_STATE_CELL_COVERAGE.tsv"))
        and t.cells.sum() == info["selected_cells"],
        "coverage",
    )
    t.columns = ["sample", "gate", "capture", "state", "cells"]
    ix = c.table(expanded / "crosswalk.tsv")
    check(
        ix["sample"].is_unique
        and ix.donor.is_unique
        and set(ix["sample"]) == set(t["sample"]) == set(info["comparison"]["donors"]),
        "donor crosswalk",
    )
    for a, b in ix.values:
        g = info["comparison"]["donors"][a]
        check(g in (case, ref) and groups.get(b, g) == g, "group mismatch")
        groups[b] = g
    t["donor"] = t["sample"].map(dict(ix.values))
    dn = sorted(groups)
    ca = np.array([groups[k] == case for k in dn])
    axis = list(states) + sorted(set(t.state) - set(states))
    flags = count.reindex(axis, fill_value=0)
    # Both conditions use the same state source; no donor-level mixing of
    # expression and within-gene isoform-fraction units.
    flags["mode"] = state_modes(flags, case, ref, routing)
    c.write(flags.rename_axis("state").reset_index(), out / "routing.tsv")
    c.write(
        pd.DataFrame(
            dict(
                donor=dn,
                condition=[groups[k] for k in dn],
                KINNEX=np.isin(dn, donors),
                expression=np.isin(dn, ix.donor),
            )
        ),
        out / "donors.tsv",
    )
    x = np.load(expanded / "expression.npz")
    genes = x["genes"]
    mat = x["sum_cp10k"]
    import hashlib

    check(
        mat.shape == (len(t), len(genes))
        and hashlib.sha256("\n".join(genes).encode()).hexdigest()
        == info["source_full_gene_axis_sha256"]
        and np.isfinite(mat).all()
        and mat.min() >= 0
        and np.allclose(mat.sum(1), t.cells * 1e4),
        "expression axis or normalization",
    )
    sub = [
        [c.scoring.split_complex(v) for v in lr[name]]
        for name in ["ligand", "receptor"]
    ]
    allg = sorted(set(g for side in sub for gs in side for g in gs))
    geneid = {g: j for j, g in enumerate(genes)}
    check(len(geneid) == len(genes), "duplicate gene")
    aliases = c.table(expanded / "aliases.tsv")
    check(
        aliases.gene.is_unique
        and set(aliases.gene) <= set(allg) - set(genes)
        and set(aliases.symbol) <= set(genes)
        and aliases.basis.ne("").all(),
        "alias evidence",
    )
    for k, g in aliases[["gene", "symbol"]].values:
        geneid[k] = geneid[g]
    audit = pd.DataFrame(
        {"gene": allg, "axis_index": [geneid.get(g, -1) for g in allg]}
    )
    audit = audit.merge(aliases, on="gene", how="left", validate="1:1")
    c.write(audit, out / "genes.tsv")
    print(
        "axes",
        len(axis),
        len(dn),
        flags["mode"].value_counts().to_dict(),
        "unresolved",
        (audit.axis_index < 0).sum(),
        flush=True,
    )
    return lr, axis, dn, ca, t, mat, sub, geneid, flags, donors, left, right


def build(data, gate, out, capture_gates=None, one_arm_sensitivity=False):
    lr, axis, dn, case, t, mat, sub, geneid, flags, donors, left, right = data
    active = (
        flags["mode"].ne("ISO") if one_arm_sensitivity else flags["mode"].eq("GE")
    ).to_numpy()
    freq = np.ones((len(axis), len(dn)))
    freq[active] = np.nan
    arrays = [np.full((len(lr), len(axis), len(dn)), np.nan) for _ in range(2)]
    for arr, source in zip(arrays, [left, right]):
        arr[:, np.where(~active)[0][:, None], pd.Index(dn).get_indexer(donors)] = (
            source[:, np.where(~active)[0], :]
        )
    selected = set(capture_gates or [gate])
    gate_rows = t[t.gate.isin(selected)].copy()
    check(set(gate_rows.gate) == selected, "missing capture")
    check(
        not gate_rows.duplicated(["sample", "gate", "capture", "state"]).any(),
        "duplicate capture rows",
    )
    totals = gate_rows.groupby("donor").cells.sum()
    index = []
    for side in sub:
        mx = max(map(len, side))
        index.append(
            np.array(
                [
                    [geneid.get(g, mat.shape[1]) for g in gs]
                    + [mat.shape[1] + 1] * (mx - len(gs))
                    for gs in side
                ]
            )
        )
    for (state, donor), tab in gate_rows.groupby(["state", "donor"]):
        i, j = axis.index(state), dn.index(donor)
        if not active[i]:
            continue
        freq[i, j] = tab.cells.sum() / totals[donor]
        vec = np.r_[mat[tab.index].sum(0) / totals[donor], np.nan, 1.0]
        for arr, ix, side in zip(arrays, index, sub):
            arr[:, i, j] = vec[ix].prod(1) ** (1 / np.array(list(map(len, side))))
    gate_rows["frequency"] = gate_rows.cells / gate_rows.donor.map(totals)
    c.write(gate_rows, out / (gate + "_coverage.tsv"))
    np.savez_compressed(
        out / (gate + "_scores.npz"),
        ligand=arrays[0],
        receptor=arrays[1],
        frequency=freq,
        states=np.array(axis),
        donors=np.array(dn),
        case=case,
        expression=active,
    )
    return arrays, freq, active


def contrast(data, gate, out, capture_gates=None, one_arm_sensitivity=False, test_assays=None):
    sensitivity_only = one_arm_sensitivity and capture_gates is not None
    lr, axis, dn, case = data[:4]
    (l, r), freq, active = build(data, gate, out, capture_gates, one_arm_sensitivity)
    flags = data[8]["mode"].to_numpy()
    parts = []
    pairs = []
    buffers = []
    slices = []
    pos = 0

    def flush():
        if not buffers:
            return
        h = c.tests(np.concatenate(buffers), case)
        start = 0
        for df, ix in slices:
            for key in ("p", "omit_min", "omit_max"):
                df[key][ix] = h[key].values[start : start + len(ix)]
            start += len(ix)
        buffers.clear()
        slices.clear()

    for i, a in enumerate(axis):
        for j, b in enumerate(axis):
            if not (active[i] or active[j]):
                continue
            has_one_arm = "one_arm_ISO" in flags[[i, j]]
            if sensitivity_only and not has_one_arm:
                continue
            x = l[:, i] * r[:, j]
            ok = np.isfinite(x)
            na = ok[:, case].sum(1)
            nb = ok[:, ~case].sum(1)
            ids = np.flatnonzero((na >= 3) & (nb >= 3))
            typ = "-".join("GE" if active[k] else "ISO" for k in [i, j])
            scope = "capture" if one_arm_sensitivity and has_one_arm else "strict"
            pairs.append((len(pairs), gate, scope, typ, a, b, len(ids)))
            if not len(ids):
                continue
            x = x[ids]
            ma = np.nanmean(x[:, case], 1)
            mb = np.nanmean(x[:, ~case], 1)
            change = ma - mb
            raw = x / (freq[i] * freq[j])
            part = dict(
                pair=np.full(len(ids), len(pairs) - 1, np.int32),
                interaction=ids.astype(np.int32),
                n_case=na[ids].astype(np.int16),
                n_reference=nb[ids].astype(np.int16),
                mean_case=ma,
                mean_reference=mb,
                delta=change,
                without_frequency=c.signed_effect(raw, case),
                p=np.ones(len(ids)),
                omit_min=np.zeros(len(ids)),
                omit_max=np.zeros(len(ids)),
            )
            parts.append(part)
            use = np.flatnonzero(np.nanmax(x, 1) != np.nanmin(x, 1))
            if test_assays is not None and typ not in test_assays:
                # Operational test stage only: preserve every effect and donor
                # record. Unexecuted tests and dependent global BH remain NA.
                for key in ("p", "omit_min", "omit_max"):
                    part[key][use] = np.nan
                continue
            if len(use):
                buffers.append(x[use])
                slices.append((part, use))
                pos += len(use)
            if pos >= 50000:
                flush()
                pos = 0
    flush()
    pairs = pd.DataFrame(
        pairs,
        columns=["pair", "gate", "scope", "assay", "sender", "receiver", "eligible"],
    )
    c.write(pairs, out / (gate + "_pairs.tsv"))
    if not parts:
        return None
    e = {k: np.concatenate([v[k] for v in parts]) for k in parts[0]}
    print(gate, len(e["p"]), np.count_nonzero(e["delta"]), flush=True)
    return pairs, e


def exports(records, lr, inv, discovery, out):
    if not records:
        c.save(out / "results.json", {"tested": 0})
        return
    allp = np.concatenate([e["p"] for pairs, e in records])
    # An unavailable exact test must not become an invented P value or a
    # global BH value corrected over an incomplete family.
    complete = np.isfinite(allp).all()
    q = c.adjust(allp) if complete else np.full(len(allp), np.nan)
    paths = c.table(discovery / "programs.tsv.gz", low_memory=False)
    roles = c.table(inv / "roles.tsv.gz")
    sig = roles[roles.role == "response"][
        ["interaction", "signature"]
    ].drop_duplicates()
    check(sig.interaction.is_unique, "multiple response keys")
    offset = 0
    totals = []
    for pairs, e in records:
        gate = pairs.gate.iat[0]
        e["q"] = q[offset : offset + len(e["p"])]
        offset += len(e["p"])
        np.savez_compressed(out / (gate + "_tests.npz"), **e)
        # Group compact integer rows first. Keep the full test family on disk.
        source, labels = pd.factorize(lr.source)
        code = e["pair"] * len(labels) + source[e["interaction"]]
        order = np.lexsort((e["interaction"], -abs(e["delta"]), code))
        ids, start, num = np.unique(code[order], return_index=True, return_counts=True)
        df = pairs.iloc[ids // len(labels)].reset_index(drop=True)
        df["source"] = labels[ids % len(labels)]
        df["tested"] = num
        for key, val in [
            ("positive", e["delta"] > 1e-12),
            ("negative", e["delta"] < -1e-12),
            ("BH05", e["q"] <= 0.05),
            ("frequency_reversal", e["delta"] * e["without_frequency"] < -1e-12),
            ("mean", e["delta"]),
            ("mean_absolute", abs(e["delta"])),
        ]:
            df[key] = np.add.reduceat(val[order], start)
            if key.startswith("mean"):
                df[key] /= num
        df["min_q"] = np.minimum.reduceat(e["q"][order], start)
        rank = np.arange(len(order)) - np.repeat(start, num) + 1
        top = order[rank <= 10]
        tab = pd.DataFrame({k: v[top] for k, v in e.items()})
        tab["rank"] = rank[rank <= 10]
        tab = (
            tab.merge(pairs, on="pair", validate="m:1")
            .merge(lr, on="interaction", validate="m:1")
            .merge(sig, on="interaction", how="left", validate="m:1")
        )
        tab = tab.merge(
            paths[["signature", "state", "delta", "q", "complete", "targets"]].rename(
                columns={
                    "state": "receiver",
                    "delta": "program_delta",
                    "q": "program_q",
                }
            ),
            on=["signature", "receiver"],
            how="left",
            validate="m:1",
        )
        tab.loc[
            ~tab.assay.eq("GE-ISO"),
            ["program_delta", "program_q", "complete", "targets"],
        ] = np.nan
        tab["association"] = tab.ligand + " → " + tab.receptor
        c.write(tab, out / (gate + "_drivers.tsv.gz"))
        show = tab[tab["rank"] <= 3].copy()
        show["effect"] = show.association + " " + show.delta.map("{:+.4g}".format)
        df = df.merge(
            show.groupby(["pair", "source"])
            .effect.agg(" | ".join)
            .rename("leading_interactions")
            .reset_index(),
            on=["pair", "source"],
            validate="1:1",
        )
        check(df.tested.sum() == len(order), "group losses")
        c.write(
            df.sort_values("mean_absolute", ascending=False),
            out / (gate + "_connections.tsv"),
        )
        totals.append(
            df.groupby(["gate", "scope", "assay"])
            .agg(
                tested=("tested", "sum"),
                BH05=("BH05", "sum"),
                min_q=("min_q", "min"),
                sign_flips=("frequency_reversal", "sum"),
            )
            .reset_index()
        )
        # All pathway identities, retaining parallel ligand-specific signals.
        pg, keys = pd.factorize(
            lr.source + "|" + lr.pathway.where(lr.pathway.ne(""), lr.ligand)
        )
        codes = e["pair"] * len(keys) + pg[e["interaction"]]
        ix = np.lexsort((e["interaction"], -abs(e["delta"]), codes))
        ky, kstart, ct = np.unique(codes[ix], return_index=True, return_counts=True)
        frame = pd.DataFrame(
            {
                "pair": ky // len(keys),
                "source_program": keys[ky % len(keys)],
                "tested": ct,
                "mean": np.add.reduceat(e["delta"][ix], kstart) / ct,
                "driver_id": e["interaction"][ix[kstart]],
                "driver_delta": e["delta"][ix[kstart]],
            }
        )
        c.write(frame, out / (gate + "_pathways.tsv.gz"))
        print(totals[-1].to_string(index=False), flush=True)
    c.write(pd.concat(totals), out / "summary.tsv")
    c.save(
        out / "results.json",
        dict(
            assessed=len(q),
            tested=int(np.isfinite(allp).sum()),
            unavailable_exact_tests=int((~np.isfinite(allp)).sum()),
            global_correction_complete=bool(complete),
            minimum_q=float(q.min()) if complete else None,
            source=c.sha(__file__),
            files={f.name: c.sha(f) for f in sorted(out.glob("*")) if f.is_file()},
        ),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ["study", "baseline", "reference_run", "iso", "expanded", "output"]:
        parser.add_argument(k, type=Path)
    parser.add_argument("--gates", nargs="+", required=True)
    parser.add_argument("--workers", type=int, default=1,
                        help="Independent batches of the unchanged exact test")
    parser.add_argument("--test-assays", nargs="+", choices=["GE-GE", "GE-ISO", "ISO-GE"],
                        help="Execute these assay batches first; retain every score and defer other variable tests, with global BH unavailable")
    parser.add_argument(
        "--routing", choices=["presence", "coverage"], default="presence",
        help="Use ISO only with >=3 donors in both conditions, otherwise GE in both (coverage); default retains historical presence routing",
    )
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument(
        "--by-gate",
        action="store_true",
        help="Reproduce the historical gate-specific comparisons",
    )
    modes.add_argument(
        "--one-arm-sensitivity",
        action="store_true",
        help="Pool captures and use expression in both arms for states measured by KINNEX in only one arm",
    )
    a = parser.parse_args()
    check(a.workers >= 1, "Invalid worker count")
    check(len(set(a.gates)) == len(a.gates), "duplicate gate")
    out = a.output
    out.mkdir(exist_ok=False, parents=True)
    data = assemble(a.baseline, a.study, a.iso, a.reference_run, a.expanded, out, a.routing)
    c.write(data[0], out / "interactions.tsv")
    c.save(
        out / "inputs.json",
        {
            str(p): c.sha(p)
            for p in [
                a.study,
                a.iso / "endpoints.npz",
                a.reference_run / "frozen.json",
                *[
                    a.expanded / f
                    for f in [
                        "expression.npz",
                        "crosswalk.tsv",
                        "aliases.tsv",
                        "coverage.tsv",
                        "fastcomm/aged_vs_young/INPUTS_VALIDATED.json",
                    ]
                ],
            ]
        },
    )
    c.save(
        out / "design.json",
        {
            "capture_gates": a.gates,
            "by_gate": a.by_gate,
            "one_arm_sensitivity": a.one_arm_sensitivity,
            "routing": a.routing,
            "test_assays": a.test_assays,
            "pooled_gene_score": "sum of linear CP10K in state / cells in selected captures from same donor",
        },
    )
    pool = mp.get_context("fork").Pool(a.workers) if a.workers > 1 else None
    original_tests = c.tests
    def dispatch(x, case):
        chunks = [part for part in np.array_split(x, min(len(x), a.workers*2)) if len(part)]
        batches = [(part, case) for part in chunks]
        frames = pool.map(exact_rows, batches) if pool else map(exact_rows, batches)
        answer = pd.concat(frames, ignore_index=True)
        check(len(answer) == len(x), "Exact-test row identity")
        print("Exact rows:", len(x), "unavailable:", int(answer.p.isna().sum()), flush=True)
        return answer
    c.tests = dispatch
    try:
        if a.by_gate:
            result = [
                contrast(data, gate, out, one_arm_sensitivity=True, test_assays=a.test_assays) for gate in a.gates
            ]
        else:
            result = [contrast(data, "pooled", out, a.gates, a.one_arm_sensitivity, a.test_assays)]
    finally:
        c.tests = original_tests
        if pool:
            pool.close()
            pool.join()
    exports(
        [x for x in result if x is not None],
        data[0],
        a.baseline / "inventory",
        a.reference_run,
        out,
    )


if __name__ == "__main__":
    main()
