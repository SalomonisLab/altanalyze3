"""Functional isoform communication. Assumption-conditional inference, no learning from examples."""

from pathlib import Path
from collections import defaultdict
import hashlib, json, gzip, re, sys, argparse, math
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.stats import false_discovery_control
import edlib

if __package__:
    from . import isoComm_functional as c, isoComm_report as report
else:
    import isoComm_functional as c, isoComm_report as report
require = c.require


def checked(root, study):
    m = report.validate(root)
    require(c.sha(study) == m["study"], "Study mismatch")
    a, p, design, axis = c.inputs(study)
    b = root / "inventory"
    tx = c.table(b / "transcript_evidence.tsv.gz")
    lr, roles = c.annotations(p)
    require(
        lr.equals(c.table(b / "interactions.tsv"))
        and roles.equals(c.table(b / "roles.tsv.gz")),
        "fastComm reference changed",
    )
    obs = c.table(b / "observations.tsv")
    require(obs.equals(design.fillna("")), "Ordered observations")
    obs = obs[obs.group.ne("")].copy()
    v = dict(np.load(b / "measurements.npz"))
    require(
        tx.column.is_unique
        and np.array_equal(axis[tx.column], tx.ensembl + ":" + tx.transcript),
        "Ordered transcripts",
    )
    require(
        list(v["states"]) == sorted(obs.state.unique())
        and list(v["donors"]) == sorted(a["groups"])
        and list(v["genes"]) == sorted(roles.gene.unique()),
        "Roster",
    )
    case = np.array([a["groups"][d] == a["contrast"][0] for d in v["donors"]])
    return a, p, tx, lr, roles, obs, v, case


def matches(ref, product, insertions=None):
    # CIGAR insertion consumes query (reference here), deletion consumes target.
    if ref == product:
        return np.arange(len(ref) + 1)
    if not product:
        return np.zeros(len(ref) + 1, int)
    cigar = edlib.align(ref, product, mode="NW", task="path")["cigar"]
    m = np.zeros(len(ref) + 1, int)
    pos = 0
    for n, k in re.findall(r"(\d+)([IDX=])", cigar):
        n = int(n)
        if k == "=":
            m[pos + 1 : pos + n + 1] = 1
        if k == "D" and insertions is not None:
            insertions.append((pos, n))
        if k != "D":
            pos += n
    require(pos == len(ref), "Global reference alignment")
    return m.cumsum()


def classify(features, loc, partners):
    ext = [
        (a, b)
        for k, d, a, b in features
        if k == "Topological domain" and d.startswith("Extracellular")
    ]
    cyt = [
        (a, b)
        for k, d, a, b in features
        if k == "Topological domain" and d.startswith("Cytoplasmic")
    ]
    anchor = any(
        k == "Transmembrane" or (k == "Lipidation" and "GPI" in d)
        for k, d, *_ in features
    )
    surface = bool(ext or "Cell membrane" in loc or "Cell surface" in loc)
    secreted = any("Secreted" in x for x in loc)
    destination = (
        "surface"
        if surface and anchor
        else (
            "secreted"
            if secreted
            else (
                "surface unresolved"
                if surface
                else (
                    "intracellular"
                    if any(
                        re.search(
                            "Cytoplasm|Nucleus|Mitochondri|endoplasmic|Golgi|Endosome|Lysosome",
                            x,
                            re.I,
                        )
                        for x in loc
                    )
                    else "unknown"
                )
            )
        )
    )
    slots = defaultdict(list)

    def inside(a, b, ranges):
        return any(i <= a <= b <= j for i, j in ranges)

    for k, d, a, b in features:
        f = (k, d, a, b)
        if k == "Signal":
            slots["traffic"].append(f)
        if k == "Transmembrane" or (k == "Lipidation" and "GPI" in d):
            slots["anchor"].append(f)
        if k == "Topological domain":
            if (a, b) in ext:
                slots["ectodomain"].append(f)
            if (a, b) in cyt:
                slots["tail"].append(f)
        if k in ("Chain", "Peptide"):
            slots["mature"].append(f)
        dom = k in ("Domain", "Repeat", "Zinc finger", "DNA binding")
        if dom and (inside(a, b, ext) or (secreted and not anchor)):
            slots["outside"].append(f)
        if dom or k in ("Active site", "Motif", "Binding site"):
            slots["effector"].append(f)
        if inside(a, b, cyt) and (
            dom
            or (
                k == "Active site"
                or (
                    k == "Motif"
                    and re.search(
                        r"ITAM|ITIM|STAT|kinase|signal transduction|activation|docking",
                        d,
                        re.I,
                    )
                )
            )
            or (
                k in ("Region", "Site")
                and re.search(
                    r"kinase|signaling|phosphorylation|recruitment|activation|docking",
                    d,
                    re.I,
                )
            )
        ):
            slots["transducer"].append(f)
        if k in ("Region", "Site", "Motif", "Mutagenesis") and re.search(
            r"\b(bind\w*|interact\w*|recognition|affinity)\b", d, re.I
        ):
            if k == "Mutagenesis" and not re.search(
                r"abolish|loss|disrupt|prevent|abrogat|impair|reduce|decrease", d, re.I
            ):
                continue
            if re.search(
                r"\b(no effect|not affect|unaffected|does not|no change|dispensable)\b",
                d,
                re.I,
            ):
                continue
            if inside(a, b, cyt):
                continue
            for name in sorted(partners):
                if re.search(
                    r"(?<![A-Za-z0-9])" + re.escape(name) + r"(?![A-Za-z0-9])", d
                ):
                    slots["partner/" + name].append(f)
    return destination, slots


def feature_scores(product, ref, slots, insertions=None):
    if insertions is None:
        insertions = []
    hits = matches(ref, product, insertions)
    values = {}
    for name, items in slots.items():
        vals = [(hits[b] - hits[a - 1]) / (b - a + 1) for k, d, a, b in items]
        values[name] = min(vals)
        if name in (
            "outside",
            "ectodomain",
            "mature",
            "transducer",
            "tail",
            "anchor",
            "effector",
        ) or name.startswith("partner/"):
            values[name + "_reference"] = min(
                (hits[b] - hits[a - 1])
                / (b - a + 1 + sum(n for p, n in insertions if a <= p < b))
                for k, d, a, b in items
            )
        if name == "traffic" and not any(
            product.startswith(ref[a - 1 : b]) for _, _, a, b in items
        ):
            # Compare positional N terminus as well as alignment. Internal fragments are not signal peptides.
            values[name] = min(
                values[name],
                min(
                    sum(i == j for i, j in zip(product[a - 1 : b], ref[a - 1 : b]))
                    / (b - a + 1)
                    for _, _, a, b in items
                ),
            )
    identity = hits[-1] / max(len(ref), len(product))
    recog = next(
        (values[k] for k in ("outside", "ectodomain", "mature") if k in values),
        identity,
    )
    sig = values.get("transducer", values.get("tail", 1.0))
    export = values.get("traffic", 1.0)
    anchor = values.get("anchor", 1.0)
    downstream = values.get("effector", identity)
    recog_ref = next(
        (
            values[k + "_reference"]
            for k in ("outside", "ectodomain", "mature")
            if k in values
        ),
        identity,
    )
    return [identity, recog, export, anchor, sig, downstream, recog_ref], {
        k: v
        for k, v in values.items()
        if k.startswith("partner/") and not k.endswith("_reference")
    }


def annotate(root, study, human, out):
    a, p, tx, lr, roles, obs, v, case = checked(root, study)
    ref = {u: (s, f, l, x) for u, s, f, l, x in map(json.loads, gzip.open(human, "rt"))}
    baseline = {
        u: s
        for u, g, e, s, ft in map(json.loads, gzip.open(p["reviewed.json.gz"], "rt"))
    }
    require(
        set(ref) == set(baseline) and all(ref[k][0] == s for k, s in baseline.items()),
        "Reference sequence mismatch",
    )
    partners = defaultdict(set)
    for r in lr.itertuples():
        lig = c.scoring.split_complex(r.ligand)
        rec = c.scoring.split_complex(r.receptor)
        for i in lig:
            partners[i].update(rec)
        for i in rec:
            partners[i].update(lig)
    calls, seqs = c.read_proteins(p, set(tx.transcript))
    features = {}
    cats = []
    links = []
    regions = []
    hashes = []
    for t in tx.itertuples():
        key = (t.orf_ensembl, t.transcript)
        require(calls[key] == (t.aa, t.nmd), "ORF identity")
        raw = seqs[key]
        require(raw.find("M") == t.first_M_zero_based, "ORF start")
        prod = raw[t.first_M_zero_based :] if t.first_M_zero_based >= 0 else ""
        hashes.append(hashlib.sha256(prod.encode()).hexdigest() if prod else "")
        if not t.uniprot:
            cats.append(
                ["unresolved", "unresolved", "unresolved", *([np.nan] * 7), 0, "", ""]
            )
            continue
        s, f, l, unknown = ref[t.uniprot]
        if t.gene not in features:
            require(
                all(0 < a <= b <= len(s) for k, d, a, b in f),
                "Invalid interval " + t.gene,
            )
            dest, slots = classify(f, l, partners[t.gene])
            features[t.gene] = dest, slots
            for group, items in slots.items():
                for k, d, start, end in items:
                    regions.append([t.gene, t.uniprot, group, k, d, start, end])
        dest, slots = features[t.gene]
        ins = []
        scores, direct = feature_scores(prod, s, slots, ins)
        inserted = sorted(
            {
                (pos, n)
                for pos, n in ins
                for k, d, i, j in slots.get("ectodomain", [])
                if i <= pos < j
            }
        )
        for name, value in direct.items():
            links.append([t.column, t.gene, name.split("/")[1], value])
        basis = next(
            (k for k in ("outside", "ectodomain", "mature") if k in slots), "sequence"
        )
        signal = (
            "transducer"
            if "transducer" in slots
            else "tail" if "tail" in slots else "unresolved"
        )
        cats.append(
            [
                dest,
                basis,
                signal,
                *scores,
                int(bool(prod)),
                json.dumps(ins),
                json.dumps(inserted),
            ]
        )
    z = pd.DataFrame(
        cats,
        columns="reference_location recognition_basis signal_basis identity recognition trafficking anchoring transduction effector reference_recognition ORF insertions ecto_insertions".split(),
    )
    z["protein_sha256"] = hashes
    z["topology"] = z.reference_location
    surface = z.reference_location.eq("surface")
    z.loc[surface & z.anchoring.lt(1), "topology"] = "altered membrane segment"
    z.loc[
        surface
        & z.anchoring.eq(0)
        & z.trafficking.eq(1)
        & z.recognition.eq(1)
        & tx.uniprot.map(
            {
                u: any(k == "Signal" for k, d, i, j in f)
                for u, (s, f, l, x) in ref.items()
            }
        ).eq(True),
        "topology",
    ] = "soluble candidate"
    z.loc[z.trafficking.lt(1), "topology"] = "altered signal peptide"
    z.loc[z.trafficking.eq(0), "topology"] = "lost signal peptide"
    z.loc[z.ORF.eq(0) & tx.uniprot.ne(""), "topology"] = "no translated ORF"
    out.mkdir(parents=True, exist_ok=True)
    c.write(pd.concat([tx, z], axis=1), out / "architecture.tsv.gz")
    c.write(
        pd.DataFrame(links, columns=["column", "gene", "partner", "retention"]),
        out / "interfaces.tsv.gz",
    )
    c.write(
        pd.DataFrame(
            regions, columns="gene accession channel type description start end".split()
        ),
        out / "regions.tsv.gz",
    )
    files = ["architecture.tsv.gz", "interfaces.tsv.gz", "regions.tsv.gz"]
    c.save(
        out / "evidence.json",
        dict(
            source=c.sha(root / "inventory/inventory.json"),
            human=c.sha(human),
            files={f: c.sha(out / f) for f in files},
        ),
    )
    print("Architecture", len(z), z.topology.value_counts(), len(links), flush=True)


def fit_dispersion(x, genes, states):
    # Multinomial factorial moments within donors, compared to between-donor diversity.
    # Mean across state-gene strata with two or more donor replicates of depth >=2.
    P = csr_matrix(
        (np.ones(x.shape[1]), (np.arange(len(genes)), genes)),
        shape=(x.shape[1], max(genes) + 1),
    )
    within = between = 0.0
    strata = 0
    for s in np.unique(states):
        z = x[states == s]
        n = (z @ P).toarray()
        usable = n >= 2
        k = usable.sum(0)
        f = z.tocoo()
        depth = n[f.row, genes[f.col]]
        f.data = np.where(depth >= 2, f.data / depth, 0.0)
        f = f.tocsr()
        sq = (f.power(2) @ P).toarray()
        same = (np.asarray(f.sum(0)).ravel() ** 2) @ P - sq.sum(0)
        ok = k >= 2
        between += np.sum(1 - same[ok] / (k[ok] * (k[ok] - 1)))
        within += np.sum(
            (((usable - sq) * n / np.maximum(1, n - 1)).sum(0))[ok] / k[ok]
        )
        strata += sum(ok)
    require(0 < within < between, "Unidentified DM dispersion")
    return float(within / (between - within)), int(strata)


def weights(t, mode="ordered"):
    # Expectations of ranked iid Uniform(0,1) draws. Bracketing profiles are sensitivity cases.
    nmd = {"ordered": [0.25, 0.5, 0.75], "strict": [0, 0, 1], "permissive": [0, 1, 1]}[
        mode
    ]
    esc = t.nmd.map(dict(zip(["NMD", "Potential-NMD", "Not-NMD"], nmd))).to_numpy()
    # Evidence for translation: reference or complete features vs other predicted ORFs.
    curated = (
        t.MANE
        | t.identity.eq(1)
        | (
            t.recognition.eq(1)
            & t.transduction.eq(1)
            & t.anchoring.eq(1)
            & t.trafficking.eq(1)
            & t.effector.eq(1)
        )
    ).values
    coding = np.where(curated, 2 / 3, 1 / 3) if mode == "ordered" else np.ones(len(t))
    require(np.isfinite(esc).all(), "NMD labels")
    return esc * coding * t.ORF.to_numpy()


def posterior(total, score_sum, alpha, prior):
    return np.divide(
        score_sum + alpha * prior,
        alpha + total,
        out=np.full_like(score_sum, np.nan, dtype=float),
        where=(alpha + total) > 0,
    )


def geometric(values):
    return np.prod(values, axis=0) ** (1 / len(values))


def roleweights(t, prob):
    # Location support is a separate evidence dimension so unknown locations are never called lost.
    present = prob * t.trafficking
    anchored = present * t.anchoring
    bind = anchored * t.recognition
    return dict(
        export=present,
        anchor=anchored,
        binding=bind,
        receptor=bind * t.transduction,
        pathway=prob * t.effector,
        soluble=present
        * (1 - t.anchoring)
        * t.recognition
        * (t.topology == "soluble candidate"),
        coding=prob,
    )


def raw_matrix(p, obs, tx):
    with c.h5py.File(p["h5"]) as h:
        g = h["X"]
        z = {"csr_matrix": c.csr_matrix, "csc_matrix": c.csc_matrix}[
            g.attrs["encoding-type"]
        ](
            (g["data"][:], g["indices"][:], g["indptr"][:]), shape=g.attrs["shape"]
        ).tocsr()
    require(
        np.isfinite(z.data).all() and (z.data >= 0).all() and (z.data % 1 == 0).all(),
        "Counts",
    )
    return z[obs.index, :][:, tx.column].astype(float)


def baseline(root, v, case, lr):
    old = (
        c.table(root / "discovery/edges.tsv.gz")
        .sort_values("edge")
        .reset_index(drop=True)
    )
    ref = np.load(root / "discovery/edge_donors.npz")
    require(
        np.array_equal(old.edge, ref["edge"])
        and np.array_equal(v["donors"], ref["donors"]),
        "Donor IDs",
    )
    S = pd.Index(v["states"])
    G = pd.Index(v["genes"])
    l, r = [
        np.stack(
            [
                c.side(v["fraction"], G.get_indexer(c.scoring.split_complex(label)))
                for label in lr[col]
            ]
        )
        for col in ["ligand", "receptor"]
    ]
    ix = old.interaction.to_numpy()
    si = S.get_indexer(old.sender)
    ri = S.get_indexer(old.receiver)
    require(
        min(si.min(), ri.min()) >= 0
        and np.array_equal(
            lr.loc[ix, ["ligand", "receptor"]].values,
            old[["ligand", "receptor"]].values,
        ),
        "Edge identities",
    )
    x = l[ix, si] * r[ix, ri]
    require(np.allclose(x, ref["score"], equal_nan=True), "Baseline score")
    y = c.change(x, case)
    for col in ["delta", "p", "q", "n_case", "n_reference"]:
        require(np.allclose(y[col], old[col], rtol=0, atol=1e-10), "Baseline " + col)
    print("Baseline verified", len(old), flush=True)
    return old, ix, si, ri


class Study:
    def __init__(self, root, study, out, human):
        self.root = root
        self.out = out
        a, p, tx, self.lr, self.roles, obs, v, self.case = checked(root, study)
        m = c.read(out / "evidence.json")
        require(
            m["human"] == c.sha(human)
            and m["source"] == c.sha(root / "inventory/inventory.json")
            and all(c.sha(out / k) == z for k, z in m["files"].items()),
            "Evidence changed",
        )
        t = c.table(out / "architecture.tsv.gz", low_memory=False)
        require(t[tx.columns].equals(tx), "Catalog identities")
        for col in [
            "recognition",
            "anchoring",
            "transduction",
            "trafficking",
            "identity",
            "effector",
            "reference_recognition",
        ]:
            t[col] = pd.to_numeric(t[col])
            require(
                t[col].isna().equals(t.uniprot.eq(""))
                and t[col].dropna().between(0, 1).all(),
                col,
            )
        self.v = v
        self.t = t
        self.g = pd.Index(v["genes"])
        self.s = pd.Index(v["states"])
        self.old, self.ix, self.si, self.ri = baseline(root, v, self.case, self.lr)
        self.link = c.table(out / "interfaces.tsv.gz")
        self.groupcode = self.g.get_indexer(t.gene)
        self.states = self.s.get_indexer(obs.state)
        self.donors = pd.Index(v["donors"]).get_indexer(obs.donor)
        require(
            min(self.groupcode.min(), self.states.min(), self.donors.min()) >= 0,
            "Index mapping",
        )
        self.x = raw_matrix(p, obs, tx)
        self.depth = v["depth"][self.states, self.donors]
        self.present = np.isfinite(v["fraction"])
        require(
            np.array_equal(self.project(np.ones(len(t))), self.depth), "Denominators"
        )
        strict = self.project(t.proxy.eq("retained").to_numpy(float)) / np.maximum(
            1, self.depth
        )
        keep = self.present[self.states, self.donors]
        require(
            np.array_equal(strict[keep], v["fraction"][self.states, self.donors][keep]),
            "Fraction check",
        )
        self.alpha, self.strata = fit_dispersion(self.x, self.groupcode, self.states)
        print("DM concentration", self.alpha, "strata", self.strata, flush=True)
        self.genes = t.groupby("gene", sort=False).indices
        self.locs = (
            t.drop_duplicates("gene").set_index("gene").reference_location.to_dict()
        )
        self.basis = t.drop_duplicates("gene").set_index("gene").signal_basis.to_dict()
        self.inc = {
            (gene, partner): d
            for (gene, partner), d in self.link.groupby(["gene", "partner"])
        }

    def project(self, w):
        return (
            self.x
            @ csr_matrix(
                (np.asarray(w, float), (np.arange(len(w)), self.groupcode)),
                shape=(len(w), len(self.g)),
            )
        ).toarray()

    def pool(self, num, gid=None, alpha=None):
        if alpha is None:
            alpha = self.alpha
        depth = self.depth if gid is None else self.depth[:, gid]
        mask = self.present if gid is None else self.present[:, :, gid]
        arr = np.full(mask.shape, np.nan)
        arr[self.states, self.donors] = np.where(
            mask[self.states, self.donors], num / np.maximum(depth, 1), np.nan
        )
        mu = np.nansum(arr, axis=1) / np.maximum(np.isfinite(arr).sum(1), 1)
        arr[self.states, self.donors] = np.where(
            mask[self.states, self.donors],
            posterior(depth, num, alpha, mu[self.states]),
            np.nan,
        )
        require(np.array_equal(np.isfinite(arr), mask), "Missingness changed")
        return arr

    def channels(self, mode):
        prob = weights(self.t, mode)
        raw = roleweights(self.t, prob)
        ans = {k: self.pool(self.project(w)) for k, w in raw.items()}
        if mode == "ordered":
            ans["inserted_receptor"] = self.pool(
                self.project(raw["receptor"] * (self.t.ecto_insertions != "[]"))
            )
            ans["binding_unpooled"] = self.pool(self.project(raw["binding"]), alpha=0.0)
            ans["receptor_unpooled"] = self.pool(
                self.project(raw["receptor"]), alpha=0.0
            )
            ans["pathway_unpooled"] = self.pool(self.project(raw["pathway"]), alpha=0.0)
        return ans, raw

    def subunit(self, g, partners, raw, z, kind, cache):
        gid = self.g.get_loc(g)
        named = tuple(sorted(k for k in partners if (g, k) in self.inc))
        if not named or kind.startswith("pathway"):
            return z[kind][:, :, gid], False
        key = g, named, kind
        if key not in cache:
            idx = self.genes[g]
            vals = []
            for name in named:
                a = self.inc[g, name].set_index("column").retention
                vals.append(a.loc[self.t.column.iloc[idx]].to_numpy())
            w = raw["anchor"].iloc[idx].to_numpy() * np.min(vals, axis=0)
            if kind.startswith("receptor"):
                w *= self.t.transduction.iloc[idx].values
            cache[key] = self.pool(
                self.x[:, idx] @ w, gid, 0 if kind.endswith("unpooled") else None
            )
        return cache[key], True

    def scores(self, mode):
        z, raw = self.channels(mode)
        n = len(self.old)
        nd = len(self.case)
        scores = {
            key: np.full((n, nd), np.nan)
            for key in (
                [
                    "ligand",
                    "receptor",
                    "binding_only",
                    "soluble",
                    "insert_related",
                    "ligand_unpooled",
                    "receptor_unpooled",
                ]
                if mode == "ordered"
                else ["ligand", "receptor"]
            )
        }
        records = []
        cache = {}
        groups = self.old.groupby("interaction").indices
        for row in self.lr.itertuples():
            q = row.interaction
            a, b = map(c.scoring.split_complex, [row.ligand, row.receptor])
            enzyme = row.interaction_class == "Non-protein Signaling"
            soluble = all(self.locs.get(g) in ("surface", "secreted") for g in a)
            membrane = all(self.locs.get(g) == "surface" for g in b)
            contact = row.interaction_class == "Cell-Cell Contact"
            named = sorted(
                {
                    g + "/" + h
                    for g in a
                    for h in b
                    if (g, h) in self.inc or (h, g) in self.inc
                }
            )
            location = (
                "metabolite machinery"
                if enzyme
                else (
                    "compatible"
                    if soluble
                    and membrane
                    and (not contact or all(self.locs.get(g) == "surface" for g in a))
                    else "unresolved or indirect"
                )
            )
            records.append(
                [
                    q,
                    location,
                    ",".join(named),
                    ";".join(g + "=" + self.locs.get(g, "unmapped") for g in a + b),
                    ";".join(g + "=" + self.basis.get(g, "unmapped") for g in b),
                ]
            )
            if q not in groups:
                continue
            j = groups[q]
            for side, genes, other, pos in [
                ("ligand", a, b, self.si[j]),
                ("receptor", b, a, self.ri[j]),
            ]:
                kind = (
                    "receptor"
                    if side == "receptor"
                    else "pathway" if enzyme else "binding"
                )
                for suffix in ["", "_unpooled"] if mode == "ordered" else [""]:
                    vals = [
                        self.subunit(g, other, raw, z, kind + suffix, cache)[0][pos]
                        for g in genes
                    ]
                    scores[side + suffix][j] = geometric(vals)
            if mode == "ordered":
                scores["binding_only"][j] = geometric(
                    [
                        self.subunit(g, a, raw, z, "binding", cache)[0][self.ri[j]]
                        for g in b
                    ]
                )
                # Contribution involving at least one receptor with a nonreference extracellular insertion.
                total = np.stack(
                    [z["receptor"][self.ri[j], :, self.g.get_loc(g)] for g in b]
                )
                alt = np.stack(
                    [
                        z["inserted_receptor"][self.ri[j], :, self.g.get_loc(g)]
                        for g in b
                    ]
                )
                fraction = np.divide(
                    alt, total, out=np.zeros_like(total), where=total > 0
                )
                scores["insert_related"][j] = scores["receptor"][j] * (
                    1 - np.prod(1 - fraction, axis=0)
                )
                scores["soluble"][j] = geometric(
                    [z["soluble"][self.ri[j], :, self.g.get_loc(g)] for g in b]
                )
        return (
            scores,
            z,
            pd.DataFrame(
                records,
                columns=[
                    "interaction",
                    "location",
                    "partner_regions",
                    "localization_evidence",
                    "signal_evidence",
                ],
            ),
        )


def tested(x, case):
    r = c.change(x, case)
    require(np.allclose(false_discovery_control(r.p), r.q), "BH check")
    return r


def programs(d, z):
    # Same target set across all measured donors of a receiver. Retain partial coverage records.
    data = []
    vals = []
    indices = []
    sign = d.roles[d.roles.role == "response"][["signature", "gene"]].drop_duplicates()
    for sig, grp in sign.groupby("signature"):
        ids = d.g.get_indexer(grp.gene)
        require(np.min(ids) >= 0, "Signature mapping")
        for i, state in enumerate(d.s):
            donors = d.v["coverage"][i, :, 0] != 0
            vals0 = z["pathway"][i][:, ids]
            avail = np.isfinite(vals0[donors]).all(axis=0)
            row = [
                sig,
                state,
                len(ids),
                int(avail.sum()),
                "|".join(grp.gene[avail]),
                "|".join(grp.gene[~avail]),
            ]
            if avail.any() and min(sum(donors & a) for a in (d.case, ~d.case)) >= 3:
                vals.append(vals0[:, avail].mean(axis=1))
                indices.append(len(data))
            data.append(row)
    out = pd.DataFrame(
        data,
        columns=[
            "signature",
            "state",
            "targets",
            "complete",
            "measured",
            "unavailable",
        ],
    )
    if vals:
        stats = tested(np.asarray(vals), d.case)
        stats.index = indices
        out = out.join(stats)
    return out


def discover(d):
    out = d.out
    old = d.old
    v = d.v
    case = d.case
    scores, z, info = d.scores("ordered")
    c.write(info, out / "roles.tsv")
    score = scores["ligand"] * scores["receptor"]
    require(
        np.array_equal(
            np.isfinite(score),
            np.isfinite(np.load(d.root / "discovery/edge_donors.npz")["score"]),
        ),
        "Observation changed",
    )
    require(
        np.all((score[np.isfinite(score)] >= 0) & (score[np.isfinite(score)] <= 1)),
        "Out of range",
    )
    stats = c.combine(scores["ligand"], scores["receptor"], case)
    require(np.allclose(false_discovery_control(stats.p), stats.q), "BH")
    edges = pd.concat(
        [
            old[
                [
                    "edge",
                    "interaction",
                    "sender",
                    "receiver",
                    "ligand",
                    "receptor",
                    "source",
                    "pathway",
                    "interaction_class",
                    "self",
                ]
            ],
            stats,
        ],
        axis=1,
    )
    edges["baseline_delta"] = old.delta
    edges["baseline_q"] = old.q
    edges["location"] = info.location.values[d.ix]
    edges["partner_regions"] = info.partner_regions.values[d.ix]
    edges["binding_delta"] = c.signed_effect(
        scores["ligand"] * scores["binding_only"], case
    )
    extra = scores["ligand"] * scores["insert_related"]
    edges["extracellular_variant_delta"] = c.signed_effect(extra, case)
    edges["soluble_delta"] = c.signed_effect(
        np.where(np.isfinite(score), scores["soluble"], np.nan), case
    )
    edges["unpooled_delta"] = c.signed_effect(
        scores["ligand_unpooled"] * scores["receptor_unpooled"], case
    )
    component = c.table(d.root / "discovery/all_components.tsv.gz")
    a = d.s.get_indexer(component.state)
    b = d.g.get_indexer(component.gene)
    require(a.min() >= 0 and b.min() >= 0, "Component mapping")
    co = component[["state", "gene"]].copy()
    co["baseline_delta"] = component.delta
    for name, w in list(z.items()):
        y = w[a, :, b]
        co[name + "_delta"] = c.signed_effect(y, case)
        if name == "pathway":
            co = pd.concat([co, tested(y, case)], axis=1)
            require(
                np.array_equal(co.n_case, component.n_case)
                and np.array_equal(co.n_reference, component.n_reference),
                "Component donors",
            )
    # Altered recognition measured separately from signaling loss. Every gene, all eligible states.
    prob = weights(d.t)
    add = {
        "inserted_ectodomain": d.t.ecto_insertions.ne("[]")
        & d.t.ecto_insertions.ne(""),
        "recognition_change": prob
        * (d.t.recognition - d.t.reference_recognition)
        * d.t.anchoring
        * d.t.trafficking,
        "secreted_product": prob * d.t.trafficking * d.t.recognition,
    }
    for name, w in add.items():
        y = d.pool(d.project(w.astype(float)))[a, :, b]
        co[name + "_delta"] = c.signed_effect(y, case)
        if name == "inserted_ectodomain":
            r = tested(y, case)
            co["insertion_p"] = r.p
            co["insertion_q"] = r.q
    path = programs(d, z)
    c.write(path, out / "programs.tsv.gz")
    print("Programs", len(path), path.p.notna().sum(), flush=True)
    signatures = (
        d.roles[d.roles.role == "response"].groupby("interaction").signature.first()
    )
    edges["signature"] = edges.interaction.map(signatures).fillna("")
    look = path.set_index(["signature", "state"])
    for k in ["delta", "q", "complete", "targets"]:
        edges["program_" + k] = (
            look[k]
            .reindex(pd.MultiIndex.from_arrays([edges.signature, edges.receiver]))
            .values
        )
    minreads = np.full(len(edges), np.inf)
    for j, ix in old.groupby("interaction").indices.items():
        row = d.lr.iloc[j]
        for label, pos in [(row.ligand, d.si), (row.receptor, d.ri)]:
            g = d.g.get_indexer(c.scoring.split_complex(label))
            depth = v["depth"][:, :, g].min(2)[pos[ix]]
            minreads[ix] = np.minimum(
                minreads[ix], np.where(np.isfinite(score[ix]), depth, np.inf).min(1)
            )
    require(np.isfinite(minreads).all() and minreads.min() > 0, "Depth")
    edges["minimum_reads"] = minreads.astype(int)
    for mode in ["strict", "permissive"]:
        tmp, chan, _ = d.scores(mode)
        y = tmp["ligand"] * tmp["receptor"]
        require(np.array_equal(np.isfinite(y), np.isfinite(score)), "Scenario coverage")
        edges[mode + "_delta"] = c.signed_effect(y, case)
        co[mode + "_delta"] = c.signed_effect(chan["pathway"][a, :, b], case)
        del tmp, chan
    dirs = edges[["delta", "strict_delta", "permissive_delta", "unpooled_delta"]]
    edges["stable_scenarios"] = (dirs.min(1) > 0) | (dirs.max(1) < 0)
    edges["min_abs_effect"] = dirs.abs().min(1)
    np.savez_compressed(
        out / "donors.npz", donors=v["donors"], edge=old.edge, score=score, **scores
    )
    np.savez_compressed(
        out / "channels.npz",
        states=v["states"],
        donors=v["donors"],
        genes=v["genes"],
        **z
    )
    c.write(co, out / "components.tsv.gz")
    c.write(edges, out / "edges.tsv.gz")
    c.write(
        edges.sort_values("delta", key=abs, ascending=False).head(100),
        out / "top100.tsv",
    )
    meta = dict(
        contrast="case minus reference",
        concentration=d.alpha,
        strata=d.strata,
        edges=len(edges),
        components=len(co),
        programs=int(path.p.notna().sum()),
        minimum_edge_q=float(edges.q.min()),
        minimum_component_q=float(co.q.min()),
        minimum_program_q=float(path.q.min()),
        compatible=int(edges.location.eq("compatible").sum()),
        named=int(edges.partner_regions.ne("").sum()),
        direction_reversals=int(((edges.delta * edges.baseline_delta) < -1e-12).sum()),
    )
    print(meta, flush=True)
    files = [
        "edges.tsv.gz",
        "components.tsv.gz",
        "roles.tsv",
        "programs.tsv.gz",
        "donors.npz",
        "channels.npz",
        "evidence.json",
        "top100.tsv",
    ]
    c.save(
        out / "frozen.json",
        dict(
            summary=meta,
            source=c.sha(__file__),
            baseline=c.sha(d.root / "discovery/frozen.json"),
            files={f: c.sha(out / f) for f in files},
        ),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ["study", "baseline", "reference", "output"]:
        p.add_argument(name, type=Path)
    opt = p.parse_args()
    root, study, human, out = opt.baseline, opt.study, opt.reference, opt.output
    require(not (out / "frozen.json").exists(), "Use a fresh output path")
    if not (out / "evidence.json").exists():
        annotate(root, study, human, out)
    discover(Study(root, study, out, human))


if __name__ == "__main__":
    main()
