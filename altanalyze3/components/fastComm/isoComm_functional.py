"""Donor-resolved functional isoform usage from long reads and fastComm annotations.
No native expression scores, historical networks or named controls are inputs.
"""

import argparse, gzip, hashlib, json, math
from collections import defaultdict
from pathlib import Path
from itertools import combinations
import pandas as pd
import numpy as np
import h5py
from scipy.sparse import csr_matrix, csc_matrix

if __package__:
    from . import scoring, isoform_overlay
else:
    from altanalyze3.components.fastComm import scoring, isoform_overlay
FEATURES = ("Signal", "Transmembrane", "Domain", "Intramembrane")


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(8 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read(p):
    return json.loads(Path(p).read_text())


def save(p, obj):
    path = Path(p)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def table(p, **kwargs):
    return pd.read_csv(p, sep="\t", keep_default_na=False, **kwargs)


def axis(h, level):
    g = h[level]
    a = g[g.attrs["_index"]].asstr()[:]
    require(pd.Index(a).is_unique and all(a), f"Invalid {level} identifiers")
    return a


def indices(p, features, targets):
    mapping = defaultdict(set)
    with p["symbol"].open() as f:
        next(f)
        for line in f:
            col = line.rstrip("\n").split("\t")
            mapping[col[0]].add(col[1])
    require(
        all(len(v) == 1 for v in mapping.values()), "Ambiguous source gene assignment"
    )
    primary = {k: next(iter(v)) for k, v in mapping.items()}
    appris = table(p["appris.tsv"], header=None, dtype=str)
    mane = set(appris.loc[appris[5].str.contains("MANE_Select"), 2])
    appris_symbols = defaultdict(set)
    appris_loci = defaultdict(set)
    for gene, ens in appris[[0, 1]].drop_duplicates().values:
        mapping[ens].add(gene)
        appris_symbols[ens].add(gene)
        appris_loci[gene].add(ens)
    for gene, ens in table(p["aliases"])[["symbol", "ensg"]].values:
        mapping[ens].add(gene)
    proteins = defaultdict(list)
    for line in gzip.open(p["reviewed.json.gz"], "rt"):
        acc, g, ens, seq, regions = json.loads(line)
        if g:
            proteins[g].append((acc, seq, regions))
            for e in ens:
                mapping[e].add(g)
    by_gene = defaultdict(list)
    ambiguities = []
    for i, v in enumerate(features):
        ens, tx = v.split(":", 1)
        if len(mapping[ens]) > 1 and mapping[ens] & targets:
            ambiguities.append(
                (ens, primary.get(ens, ""), "|".join(sorted(mapping[ens])))
            )
        g = primary.get(ens) or (
            next(iter(mapping[ens])) if len(mapping[ens]) == 1 else ""
        )
        # Reconcile verified renames by exact bidirectionally unique Ensembl IDs.
        # A competing required primary symbol keeps its own measurements.
        if g not in targets and len(appris_symbols[ens]) == 1:
            current = next(iter(appris_symbols[ens]))
            if current in targets and appris_loci[current] == {ens}:
                g = current
        if g in targets:
            by_gene[g].append((i, ens, tx))
    return by_gene, proteins, mane, sorted(set(ambiguities))


def read_proteins(p, txs):
    calls = {}
    with p["protein"].open() as f:
        next(f)
        for row in f:
            e, t, aa, nmd, *_ = row.rstrip().split("\t")
            if t not in txs:
                continue
            key = (e.split(";")[0], t)
            value = (int(aa), nmd)
            require(
                key not in calls or calls[key] == value,
                "Conflicting protein calls " + str(key),
            )
            calls[key] = value
    seqs = {}
    with gzip.open(p["fasta"], "rt") as f:
        key = None
        for line in f:
            if line.startswith(">"):
                tx = line[1:].split()[0]
                key = (
                    (line.split("gene_id:")[-1].strip().split(";")[0], tx)
                    if tx in txs
                    else None
                )
                if key:
                    require(key not in seqs, "Duplicate sequence " + str(key))
                    seqs[key] = ""
            elif key:
                seqs[key] += line.strip()
    return calls, seqs


def architecture(sequence, ref, types):
    """Conservative sequence-retention proxy, not a binding or translation assay."""
    if not sequence or ref is None:
        return None, "", ""
    accession, reference, regions = ref
    if any(None in (a, b) for k, d, a, b in regions if k in types):
        return (
            (True, "full protein", "")
            if sequence == reference
            else (None, "", "undefined feature boundary")
        )
    regions = sorted((a, b, k, d) for k, d, a, b in regions if k in types)
    if not regions:
        return (
            sequence == reference,
            "full protein" if sequence == reference else "",
            "" if sequence == reference else "full protein differs",
        )
    retained = []
    altered = []
    last = -1
    for a, b, k, d in regions:
        motif = reference[a - 1 : b]
        require(
            a > 0 and len(motif) == b - a + 1 and b >= a, "Invalid reference interval"
        )
        i = sequence.find(motif, max(0, last))
        label = f"{k} {d} [{a}-{b}]".replace(";", ",")
        if i < 0:
            altered.append(label)
        else:
            retained.append(label)
            last = i
    return not altered, ";".join(retained), ";".join(altered)


def catalog(p, features, targets, out):
    by_gene, proteins, mane, ambiguities = indices(p, features, targets)
    txs = {t for v in by_gene.values() for _, _, t in v}
    calls, seqs = read_proteins(p, txs)
    print(
        "Matched",
        len(by_gene),
        "of",
        len(targets),
        "genes,",
        len(txs),
        "transcripts,",
        len(calls),
        "ORF records,",
        len(seqs),
        "sequences",
    )
    keys = {t: (e, t) for e, t in calls}
    require(
        set(keys) == txs and len(keys) == len(calls) and set(calls) == set(seqs),
        "ORF identity",
    )
    counts = defaultdict(int)
    for feature in features:
        counts[feature.split(":", 1)[1]] += 1
    rows = []
    for gene, vals in sorted(by_gene.items()):
        refs = proteins[gene]
        ref = refs[0] if len(refs) == 1 else None
        for idx, ens, tx in vals:
            key = keys[tx]
            aa, nmd = calls[key]
            raw = seqs[key]
            if ens != key[0]:
                # Exact unique transcript, zero ORF in both protein sources.
                # Retain original count locus and both IDs. Never transfer coding sequence.
                require(
                    counts[tx] == 1 and not raw and (aa, nmd) == (0, "NMD"),
                    ("Locus discrepancy", ens, key, aa, nmd),
                )
            # Exact AltAnalyze export_protein_summary convention: first M, -1 if absent.
            start = raw.find("M")
            require(
                len(raw[start:]) == aa and (start >= 0 or nmd == "NMD"),
                ("ORF length discrepancy", gene, tx, len(raw), aa, start),
            )
            seq = raw[start:] if start >= 0 else ""
            is_intact, retained, changed = architecture(seq, ref, FEATURES)
            proxy = "unknown"
            if nmd in ("NMD", "Potential-NMD"):
                proxy = "NMD risk"
            elif nmd == "Not-NMD" and is_intact is not None:
                proxy = "retained" if is_intact else "reference differs"
            rows.append(
                (
                    idx,
                    gene,
                    ens,
                    tx,
                    tx in mane,
                    aa,
                    nmd,
                    ref[0] if ref else "",
                    proxy,
                    retained,
                    changed,
                    len(raw),
                    start,
                    key[0],
                )
            )
    cat = pd.DataFrame(
        rows,
        columns=[
            "column",
            "gene",
            "ensembl",
            "transcript",
            "MANE",
            "aa",
            "nmd",
            "uniprot",
            "proxy",
            "retained_features",
            "altered_or_unmatched_features",
            "fasta_length",
            "first_M_zero_based",
            "orf_ensembl",
        ],
    )
    require(cat.column.is_unique and len(cat) == len(txs), "Transcript coverage")
    cat.to_csv(out / "transcript_evidence.tsv.gz", sep="\t", index=False)
    pd.DataFrame(
        ambiguities, columns=["ensembl", "source_symbol", "other_reference_names"]
    ).to_csv(out / "symbol_conflicts.tsv", sep="\t", index=False)
    return cat


SOURCES = {
    "axes",
    "meta",
    "h5",
    "lr",
    "response",
    "protein",
    "fasta",
    "symbol",
    "aliases",
    "appris.tsv",
    "reviewed.json.gz",
}


def write(d, path):
    d.to_csv(path, index=False, sep="\t", float_format="%.12g")


def inputs(config):
    a = read(config)
    require(
        set(a) == {"sources", "groups", "contrast", "methods"}
        and set(a["sources"]) == SOURCES,
        "Invalid input contract",
    )
    require(
        a["methods"]
        == {
            "scoring.py": sha(scoring.__file__),
            "overlay_code": sha(isoform_overlay.__file__),
        },
        "fastComm version mismatch",
    )
    paths = {k: (config.parent / v["path"]).resolve() for k, v in a["sources"].items()}
    for k, p in paths.items():
        require(sha(p) == a["sources"][k]["sha256"], "Input changed " + k)
    groups = a["groups"]
    require(
        len(a["contrast"]) == 2 and set(a["contrast"]) == set(groups.values()),
        "Contrast",
    )
    meta = table(paths["meta"], dtype=str)
    require(
        set(groups.items())
        == {
            (u.strip(), v.strip())
            for u, v in zip(meta.uid, meta.groups)
            if v.strip() in a["contrast"]
        },
        "Sample conditions",
    )
    with gzip.open(paths["axes"], "rt") as f:
        baseline = json.load(f)
    with h5py.File(paths["h5"]) as h:
        obs, var = axis(h, "obs"), axis(h, "var")
        require(
            list(obs) == baseline["obs"] and list(var) == baseline["var"],
            "Ordered identities changed",
        )
        require(tuple(h["X"].attrs["shape"]) == (len(obs), len(var)), "Matrix shape")
    design = pd.DataFrame(
        [x.removesuffix("-isoform").rsplit(".", 1) for x in obs],
        columns=["state", "donor"],
    )
    design["group"] = design.donor.map(groups)
    require(
        set(groups) <= set(design.donor) and not design.duplicated().any(),
        "Donor-state identities",
    )
    return a, paths, design, var


def annotations(paths):
    lr = table(paths["lr"], dtype=str)[
        ["source", "ligand", "receptor", "pathway", "interaction_class"]
    ].copy()
    require(
        not lr.duplicated(["source", "ligand", "receptor", "pathway"]).any(),
        "Duplicate interaction",
    )
    lr.insert(0, "interaction", np.arange(len(lr)))
    signatures = isoform_overlay.load_signatures(paths["response"], 50)
    members = []
    for i in lr.itertuples():
        l, r, t, key = isoform_overlay.edge_components(
            i.ligand, i.receptor, i.pathway, signatures
        )
        require(
            l
            and r
            and tuple(l) == scoring.split_complex(i.ligand)
            and tuple(r) == scoring.split_complex(i.receptor),
            "Complex parse",
        )
        for role, genes in [("ligand", l), ("receptor", r), ("response", t)]:
            require(len(set(genes)) == len(genes), "Duplicate subunit")
            members.extend(
                (i.interaction, role, g, key if role == "response" else "")
                for g in genes
            )
    return lr, pd.DataFrame(
        members, columns=["interaction", "role", "gene", "signature"]
    )


def partition(x, cat):
    """Counts partitioned before normalizing within each gene in each donor/state."""
    genes = pd.Index(sorted(cat.gene.unique()))
    code = genes.get_indexer(cat.gene)
    masks = [
        cat.proxy == m for m in ["retained", "reference differs", "NMD risk", "unknown"]
    ]

    def project(mask):
        y = csr_matrix(
            (np.asarray(mask, float), (np.arange(len(cat)), code)),
            shape=(len(cat), len(genes)),
        )
        return (x @ y).toarray()

    totals = project(np.ones(len(cat)))
    parts = np.stack([project(m) for m in masks], axis=-1)
    require(np.array_equal(parts.sum(axis=-1), totals), "Count conservation")
    shares = np.divide(
        parts,
        totals[:, :, None],
        out=np.full(parts.shape, np.nan),
        where=totals[:, :, None] > 0,
    )
    eligible = (
        (totals > 0)
        & (parts[:, :, 3] == 0)
        & np.isin(genes, cat.loc[cat.uniprot.ne(""), "gene"])[None, :]
    )
    return genes, code, totals, shares, eligible


def inventory(config, out):
    a, p, design, var = inputs(config)
    lr, members = annotations(p)
    targets = set(members.gene)
    print(
        len(lr),
        "interactions",
        len(targets),
        "components incl. response targets",
        flush=True,
    )
    out.mkdir(parents=True, exist_ok=False)
    cat = catalog(p, var, targets, out)
    require(
        np.array_equal(var[cat.column], (cat.ensembl + ":" + cat.transcript).values),
        "Transcript crosswalk",
    )
    with h5py.File(p["h5"]) as h:
        g = h["X"]
        x = {"csr_matrix": csr_matrix, "csc_matrix": csc_matrix}[
            g.attrs["encoding-type"]
        ](
            (g["data"][:], g["indices"][:], g["indptr"][:]),
            shape=(len(design), len(var)),
        ).tocsr()
    require(
        np.isfinite(x.data).all() and (x.data >= 0).all() and (x.data % 1 == 0).all(),
        "Non-integer transcript count",
    )
    cohort = design[design.group.notna()].copy()
    sub = x[cohort.index, :][:, cat.column].astype(float)
    genes, code, totals, shares, eligible = partition(sub, cat)
    write(design, out / "observations.tsv")
    write(lr, out / "interactions.tsv")
    write(members, out / "roles.tsv.gz")
    allg = sorted(targets)
    ids = table(p["appris.tsv"], header=None, dtype=str)
    byid = ids.groupby(0)[1].agg(lambda s: "|".join(sorted(set(s))))
    master = {x.split(":")[0] for x in var}
    audit = pd.DataFrame(
        {
            "gene": allg,
            "mapped": [g in genes for g in allg],
            "appris": [byid.get(g, "") for g in allg],
        }
    )
    audit["locus_in_matrix"] = audit.appris.apply(
        lambda s: bool(set(s.split("|")) & master)
    )
    write(audit, out / "mapping.tsv")
    states = sorted(cohort.state.unique())
    donors = sorted(a["groups"])
    require(
        len(donors) <= 63, "Packed coverage supports at most 63 donors per contrast"
    )
    dims = (len(states), len(donors), len(allg))
    tensor = np.full(dims, np.nan)
    reason = np.zeros(dims, np.uint8)
    depth = np.zeros(dims, np.float64)
    cols = pd.Index(allg).get_indexer(genes)
    for i, v in enumerate(cohort.itertuples()):
        j, k = states.index(v.state), donors.index(v.donor)
        reason[j, k, :] = 1
        reason[j, k, cols] = np.select(
            [totals[i] == 0, ~eligible[i]], [2, 3], default=4
        )
        tensor[j, k, cols] = np.where(eligible[i], shares[i, :, 0], np.nan)
        depth[j, k, cols] = totals[i]
    np.savez_compressed(
        out / "measurements.npz",
        states=np.array(states),
        donors=np.array(donors),
        genes=np.array(allg),
        fraction=tensor,
        coverage=reason,
        depth=depth,
    )
    ii, jj = np.nonzero(totals)
    subrows = cohort.iloc[ii].reset_index(drop=True)
    subrows["gene"] = genes[jj]
    subrows["gene_reads"] = totals[ii, jj]
    subrows["assessable"] = eligible[ii, jj]
    for k, label in enumerate(["retained", "reference_differs", "nmd_risk", "unknown"]):
        subrows[label] = shares[ii, jj, k]
    write(subrows, out / "within_gene.tsv.gz")
    obs_i, tx_j = sub.nonzero()
    f = pd.DataFrame(
        {
            "observation": cohort.index[obs_i],
            "column": cat.column.values[tx_j],
            "fraction": sub.data / totals[obs_i, code[tx_j]],
        }
    )
    write(f, out / "transcript_fractions.tsv.gz")
    save(
        out / "inventory.json",
        dict(
            config=sha(config),
            files={f.name: sha(f) for f in sorted(out.iterdir()) if f.is_file()},
            n_states=len(states),
            n_donors=len(donors),
            n_genes=len(genes),
            n_tx=len(cat),
            n_targets=len(targets),
            n_pairs=len(lr),
        ),
    )


def side(values, ids):
    """Geometric mean with no pseudocount and strict propagation of unknowns."""
    a = values[..., ids]
    require(
        len(ids) > 0 and np.all(np.isnan(a) | ((a >= 0) & (a <= 1))),
        "Invalid component fraction",
    )
    return a.prod(axis=-1) ** (1 / len(ids))


def signed_effect(x, case):
    return np.nanmean(x[:, case], axis=1) - np.nanmean(x[:, ~case], axis=1)


def tests(x, case):
    """All label assignments conditional on available donors and group sizes."""
    require(np.all(np.isfinite(x) | np.isnan(x)), "Nonfinite score")
    lab = np.isfinite(x)
    n1 = lab[:, case].sum(1)
    n0 = lab[:, ~case].sum(1)
    require(np.all((n1 >= 3) & (n0 >= 3)), "Group coverage")
    effect = signed_effect(x, case)
    p = np.empty(len(x))
    lo = p.copy()
    hi = p.copy()
    for a, b in np.unique(np.c_[n1, n0], axis=0):
        mask = (n1 == a) & (n0 == b)
        z = np.c_[x[mask][:, case], x[mask][:, ~case]]
        z = z[np.isfinite(z)].reshape(-1, a + b)
        m = math.comb(a + b, a)
        require(m <= 2000000, "Exact enumeration exceeds design limit")
        weights = np.full((m, a + b), -1 / b)
        for j, idx in enumerate(combinations(range(a + b), a)):
            weights[j, list(idx)] = 1 / a
        size = max(1, 2000000 // m)
        idx = np.where(mask)[0]
        for k in range(0, len(idx), size):
            ix = idx[k : k + size]
            contrasts = z[k : k + size] @ weights.T
            require(np.allclose(contrasts[:, 0], effect[ix]), "Contrast order")
            p[ix] = (abs(contrasts) >= abs(effect[ix, None]) - 1e-12).mean(axis=1)
        left, right = z[:, :a], z[:, a:]
        jack = np.c_[
            (left.sum(1, keepdims=True) - left) / (a - 1)
            - right.mean(1, keepdims=True),
            left.mean(1, keepdims=True)
            - (right.sum(1, keepdims=True) - right) / (b - 1),
        ]
        lo[mask] = jack.min(1)
        hi[mask] = jack.max(1)
    return pd.DataFrame(
        dict(
            n_case=n1,
            n_reference=n0,
            mean_case=np.nanmean(x[:, case], 1),
            mean_reference=np.nanmean(x[:, ~case], 1),
            delta=effect,
            p=p,
            omit_min=lo,
            omit_max=hi,
            stable=(lo > 1e-12) | (hi < -1e-12),
        )
    )


def adjust(p):
    p = np.asarray(p)
    require(
        np.isfinite(p).all() and ((p > 0) & (p <= 1)).all(), "Invalid probabilities"
    )
    order = np.argsort(p)
    q = np.empty(len(p))
    q[order] = np.minimum.accumulate(
        (p[order] * len(p) / np.arange(1, len(p) + 1))[::-1]
    )[::-1]
    return q


def change(x, case):
    data = tests(x, case)
    data["q"] = adjust(data.p)
    return data


def combine(ligand, receptor, case):
    x = ligand * receptor
    good = np.isfinite(x)
    l = np.where(good, ligand, np.nan)
    r = np.where(good, receptor, np.nan)
    results = change(x, case)
    # Symmetric decomposition of the difference in means of donor products.
    for c, lab in [(case, "case"), (~case, "reference")]:
        results["ligand_" + lab] = np.nanmean(l[:, c], axis=1)
        results["receptor_" + lab] = np.nanmean(r[:, c], axis=1)
    for a, b in [("ligand", "receptor"), ("receptor", "ligand")]:
        results[a + "_term"] = (
            (results[a + "_case"] - results[a + "_reference"])
            * (results[b + "_case"] + results[b + "_reference"])
            / 2
        )
    results["covariation_term"] = (
        results.delta - results.ligand_term - results.receptor_term
    )
    return results


def bundles(a, lr, states, genes, donors, frac, case, out):
    index = {g: i for i, g in enumerate(genes)}

    def assemble(items):
        cache = {
            v: side(frac, [index[g] for g in scoring.split_complex(v)])
            for v in items.unique()
        }
        return np.stack([cache[v] for v in items])

    bits = 1 << np.arange(len(donors), dtype=np.uint64)
    l = assemble(lr.ligand)
    r = assemble(lr.receptor)

    def cover(v):
        return np.isfinite(v).astype(np.uint64) @ bits

    left, right = cover(l), cover(r)
    # These lossless masks index even unavailable combinations without dropping rows.
    np.savez_compressed(
        out / "universe.npz",
        ligand_masks=left,
        receptor_masks=right,
        states=states,
        donors=donors,
        interaction=lr.interaction.values,
    )
    counts = np.zeros((len(lr), len(donors) + 1, len(donors) + 1), dtype=np.int32)
    if len(donors) <= 16:
        pop = np.array([n.bit_count() for n in range(2 ** len(donors))], dtype=np.int16)
    rows = []
    for i in range(len(lr)):
        m = left[i, :, None] & right[i, None, :]
        if len(donors) <= 16:
            na = pop[m & bits[case].sum()]
            nb = pop[m & bits[~case].sum()]
        else:
            na = sum((m & b) > 0 for b in bits[case])
            nb = sum((m & b) > 0 for b in bits[~case])
        np.add.at(counts[i], (na, nb), 1)
        s, t = np.nonzero((na >= 3) & (nb >= 3))
        if len(s):
            rows.append(np.c_[np.full(len(s), i), s, t])
    require((counts.sum((1, 2)) == len(states) ** 2).all(), "Incomplete universe")
    ii, aa, bb = np.nonzero(counts)
    write(
        pd.DataFrame(
            dict(
                interaction=ii,
                n_case=aa,
                n_reference=bb,
                combinations=counts[ii, aa, bb],
            )
        ),
        out / "coverage.tsv.gz",
    )
    ix, s, t = np.vstack(rows).T if rows else np.empty((3, 0), int)
    ligand = l[ix, s]
    receptor = r[ix, t]
    d = lr.iloc[ix].reset_index(drop=True).copy()
    d.insert(1, "sender", states[s])
    d.insert(2, "receiver", states[t])
    data = pd.concat([d, combine(ligand, receptor, case)], axis=1)
    data["self"] = s == t
    data.insert(0, "edge", np.arange(len(d)))
    np.savez_compressed(
        out / "edge_donors.npz",
        edge=data.edge.values,
        donors=donors,
        ligand=ligand,
        receptor=receptor,
        score=ligand * receptor,
    )
    return data


def sort_effect(x, keys):
    return x.assign(abs_delta=x.delta.abs()).sort_values(
        ["abs_delta", *keys], ascending=[False] + [True] * len(keys), kind="stable"
    )


def run(config, base, out):
    a, p, design, var = inputs(config)
    meta = read(base / "inventory.json")
    require(meta["config"] == sha(config), "Changed study definition")
    for name, h in meta["files"].items():
        require(sha(base / name) == h, "Inventory changed " + name)
    lr = table(base / "interactions.tsv")
    members = table(base / "roles.tsv.gz")
    v = np.load(base / "measurements.npz")
    states, donors, genes, frac = [
        v[k] for k in ["states", "donors", "genes", "fraction"]
    ]
    require(
        np.array_equal(genes, sorted(set(members.gene)))
        and np.array_equal(donors, sorted(a["groups"]))
        and np.array_equal(
            states, sorted(design.loc[design.group.notna(), "state"].unique())
        ),
        "Study identities",
    )
    case = np.array([a["groups"][d] == a["contrast"][0] for d in donors])
    require(np.array_equal(np.isfinite(frac), v["coverage"] == 4), "Fraction mask")
    out.mkdir(parents=True, exist_ok=False)
    ii, jj = np.nonzero(
        (np.isfinite(frac[:, case]).sum(1) >= 3)
        & (np.isfinite(frac[:, ~case]).sum(1) >= 3)
    )
    z = change(frac[ii, :, jj], case)
    z.insert(0, "state", states[ii])
    z.insert(1, "gene", genes[jj])
    z = sort_effect(z, ["state", "gene"])
    write(z, out / "all_components.tsv.gz")
    print("Component tests", len(z), flush=True)
    edges = bundles(a, lr, states, genes, donors, frac, case, out)
    edges = sort_effect(edges, ["sender", "receiver", "interaction"])
    write(edges, out / "edges.tsv.gz")
    print("Direct tests", len(edges), flush=True)
    response = members[members.role == "response"][
        ["signature", "gene"]
    ].drop_duplicates()
    signatures = response.merge(z, on="gene", how="left")
    write(signatures, out / "response_components.tsv.gz")
    valid = signatures[signatures.state.notna()]
    top = sort_effect(valid, ["signature", "state", "gene"]).drop_duplicates(
        ["signature", "state"]
    )
    write(top, out / "response_leads.tsv.gz")
    pathway_report(edges, lr, members, z, out)
    save(
        out / "frozen.json",
        dict(
            study=sha(config),
            source=sha(base / "inventory.json"),
            method=sha(__file__),
            files={f.name: sha(f) for f in sorted(out.iterdir()) if f.is_file()},
            contrast=a["contrast"],
            total=len(lr) * len(states) ** 2,
            assessed=len(edges),
            component_tests=len(z),
            edge_min_q=float(edges.q.min()) if len(edges) else None,
            component_min_q=float(z.q.min()) if len(z) else None,
            edge_q05=int((edges.q <= 0.05).sum()),
            component_q05=int((z.q <= 0.05).sum()),
        ),
    )


def pathway_report(edges, lr, members, z, out):
    """Keep ligand-specific response evidence separate from the physical subunits."""
    m = members[members.role == "response"]
    assignments = edges[["interaction", "receiver"]].drop_duplicates()
    profile = assignments.merge(m, on="interaction", how="left").merge(
        z.rename(columns={"state": "receiver"}),
        on=["receiver", "gene"],
        how="left",
        validate="m:1",
    )
    keys = ["interaction", "receiver"]
    n = profile.groupby(keys).agg(
        targets=("gene", "count"),
        assessed=("delta", "count"),
        median_shift=("delta", "median"),
        increases=("delta", lambda x: int((x > 1e-12).sum())),
        decreases=("delta", lambda x: int((x < -1e-12).sum())),
    )
    best = profile.sort_values(
        ["abs_delta", "gene"], ascending=[False, True]
    ).drop_duplicates(keys)
    dest = best.merge(n.reset_index(), on=keys, validate="1:1")
    write(dest, out / "receiver_programs.tsv.gz")
    a = edges.merge(
        dest[
            keys
            + ["signature", "gene", "delta", "q", "targets", "assessed", "median_shift"]
        ].rename(
            columns={
                "gene": "leading_response",
                "delta": "response_delta",
                "q": "response_q",
            }
        ),
        on=keys,
        how="left",
        validate="m:1",
    )
    require(len(edges) == len(a), "Response join")
    a["program"] = a.pathway.where(a.pathway != "", a.ligand)
    write(a, out / "integrated.tsv.gz")
    group = ["source", "program"]
    info = (
        a.groupby(group)
        .agg(
            comparisons=("edge", "size"),
            median_delta=("delta", "median"),
            positive=("delta", lambda x: int((x > 1e-12).sum())),
            negative=("delta", lambda x: int((x < -1e-12).sum())),
            stable=("stable", "sum"),
            response_annotated=("response_delta", "count"),
        )
        .reset_index()
    )
    all_programs = lr.assign(program=lr.pathway.where(lr.pathway != "", lr.ligand))[
        group
    ].drop_duplicates()
    summary = all_programs.merge(info, on=group, how="left").merge(
        a.drop_duplicates(group)[
            group
            + ["edge", "sender", "receiver", "ligand", "receptor", "delta", "p", "q"]
        ],
        on=group,
        how="left",
    )
    write(summary, out / "programs.tsv")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["prepare", "discover", "run"])
    parser.add_argument("config", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    base = args.output / "inventory"
    if args.action in ("prepare", "run"):
        inventory(args.config, base)
    if args.action in ("discover", "run"):
        run(args.config, base, args.output / "discovery")


if __name__ == "__main__":
    main()
