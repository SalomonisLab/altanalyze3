"""Contextual isoform evidence. No cross-cohort imputation or modification of native scores."""

import gzip
import importlib.util
import json
import math
from collections import defaultdict
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix, csc_matrix

if __package__:
    from .isoComm import KEY, read, save, table, require, sha, verify, axis
else:
    from isoComm import KEY, read, save, table, require, sha, verify, axis


def native_overlay(p):
    require(
        sha(p["overlay_code"])
        == "4aa29656079b71af5dc11209f4c2cc89a042a59cff31b81ed568926647b3ac96",
        "Overlay source changed",
    )
    spec = importlib.util.spec_from_file_location(
        "native_isoform_overlay", p["overlay_code"]
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def lineage(state):
    # Frozen Figure 3 cross-lineage display rules (filter_lineage_stromal.py).
    if state.startswith(("T CD", "CD4 T", "CD8 T")) or state == "MAIT":
        return "T"
    if (
        state.startswith(("Pro-B", "pre-B", "Transitional-B", "B Memory"))
        or state == "Plasma Cell"
    ):
        return "B"
    if state.startswith(("MEP-Eryth", "ERP-", "Erythroblast")):
        return "Erythroid"
    if state.startswith(("MKP-", "MK-")):
        return "Megakaryocyte"
    if state.startswith(("preNeu", "immNeu")):
        return "Neutrophil"
    if state.startswith(
        ("Mono-", "Intermediate Mono", "Non-Classical Mono")
    ) or state in {"cMOP", "Mac"}:
        return "Monocyte/macrophage"
    if state.startswith("NK-"):
        return "NK"
    return state


def native_view(x, p, ref, groups):
    payload = read(p["payload"])
    th = payload["display_filter"]
    x["display_pass"] = (
        (x.fdr <= th["fdr"])
        & (x.log2fc.abs() >= th["min_abs_delta_score"])
        & (x[["n_case", "n_control"]].min(axis=1) >= th["min_observed_donors"])
        & (x.sender_state.map(lineage) != x.receiver_state.map(lineage))
    )
    strict = x[x.display_pass]
    require(
        len(strict) == payload["summary"]["passing_display_LR_rows"],
        "Display lineage mismatch",
    )
    sums = strict.groupby(KEY[:2]).log2fc.sum()
    n = th["differential_pair_cap"] // 2
    expected = set(sums.nlargest(n).index) | set(sums.nsmallest(n).index)
    y = table(
        ref, usecols=["split", *KEY, "lr_expression_score", "lr_within_lr_percentile"]
    )
    y["group"] = y.split.map(groups)
    high = y[
        (y.lr_within_lr_percentile >= th["shared_native_within_LR_percentile"])
        & (y.lr_expression_score >= th["shared_min_score"])
    ]
    support = high.groupby(KEY + ["group"]).split.nunique().unstack(fill_value=0)
    eligible = np.ones(len(support), dtype=bool)
    for g in ["young", "aged"]:
        eligible &= support[g] >= max(
            th["shared_min_high_rank_donors"],
            math.ceil(
                list(groups.values()).count(g) * th["shared_min_cohort_roster_fraction"]
            ),
        )
    x["shared_support"] = pd.MultiIndex.from_frame(x[KEY]).isin(support.index[eligible])
    x["figure3_arrow"] = ""
    ids = []
    for item in payload["elements"]:
        d = item["data"]
        if "source" not in d:
            continue
        a, b = [d[k].split("::", 1)[1] for k in ("source", "target")]
        pair = (x.sender_state == a) & (x.receiver_state == b)
        if d["direction"] == "shared":
            mask = pair & x.shared_support
            for g, s in [("aged", "case"), ("young", "control")]:
                require(
                    np.isclose(x.loc[mask, "mean_" + g].sum(), d[s + "_total_score"]),
                    f"Shared activity {a} {b}",
                )
        else:
            mask = pair & x.display_pass
            require(
                (a, b) in expected
                and mask.sum() == d["n_interactions"]
                and np.isclose(sums[a, b], d["delta_score"]),
                "Arrow mismatch " + a + " → " + b,
            )
        ids.append((a, b))
        x.loc[mask, "figure3_arrow"] = f"{len(ids):02}"
    require(len(set(ids)) == 12 and expected <= set(ids), "Original arrow roster")
    return payload


def indices(p, features, targets):
    mapping = defaultdict(set)
    with p["symbol"].open() as f:
        next(f)
        for line in f:
            col = line.rstrip("\n").split("\t")
            mapping[col[4].split(":")[0]].add(col[0])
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
    rules = read(p["rules.json"])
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
            is_intact, retained, changed = architecture(seq, ref, rules["features"])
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
    for c in rules["controls"]:
        for v in ["reference", "short"]:
            z = cat[
                (cat.gene == c["gene"])
                & (cat.ensembl == c["id"])
                & (cat.transcript == c[v])
            ]
            require(
                len(z) == 1
                and z.aa.iloc[0] == c["aa" if v == "reference" else "short_aa"]
                and z.nmd.iloc[0] == ("Not-NMD" if v == "reference" else c["nmd"]),
                f"Control {c[v]}",
            )
            if v == "reference":
                require(
                    z.MANE.iloc[0] and z.proxy.iloc[0] == "retained",
                    "Reference architecture " + c["gene"],
                )
            if "domain" in c:
                dom = table(p[c["gene"]])
                a = dom[
                    (dom.reference_protein == c["ref_protein"])
                    & (dom.name == c["domain"])
                    & (dom.isoform_id == c[v])
                ]
                require(
                    len(a) == 1
                    and (float(a.exact_fraction.iloc[0]) == 1) == (v == "reference")
                    and (float(a.genomic_coverage.iloc[0]) == 1) == (v == "reference"),
                    "Domain check " + c[v],
                )
    cat.to_csv(out / "transcript_evidence.tsv.gz", sep="\t", index=False)
    pd.DataFrame(
        ambiguities, columns=["ensembl", "source_symbol", "other_reference_names"]
    ).to_csv(out / "symbol_conflicts.tsv", sep="\t", index=False)
    return cat


def component_roster(p, edges):
    mod = native_overlay(p)
    signatures = mod.load_signatures(p["response"], 50)
    paths = {(r.ligand, r.receptor): r.pathway for r in table(p["lr"]).itertuples()}
    rows = []
    for a, b in (
        edges[["ligand", "receptor"]]
        .drop_duplicates()
        .itertuples(index=False, name=None)
    ):
        lig, rec, targets, source = mod.edge_components(a, b, paths[a, b], signatures)
        for role, items in [("sender", lig), ("receiver", rec), ("response", targets)]:
            rows.extend((a, b, role, g, source or "") for g in items)
    return pd.DataFrame(
        rows, columns=["ligand", "receptor", "role", "component", "response_source"]
    )


def checked_edges(root, mode):
    out = root / mode
    v = read(out / "parity.json")
    require(
        v["status"] == "PASS"
        and v["reference"] == sha(out / "reference.json")
        and v["edges_sha256"] == sha(out / "edges.tsv.gz"),
        "Missing or invalid native parity",
    )
    return pd.read_csv(out / "edges.tsv.gz", sep="\t", keep_default_na=True), v


def prepare(root):
    out = root / "isoforms"
    p, groups = verify(out, "isoforms")
    mar, meta = checked_edges(root, "marrow")
    kin, _ = checked_edges(root, "kinnex")
    native = read(root / "marrow/reference.json")["sources"]["ref"]
    require(sha(native["path"]) == native["sha256"], "Invalid marrow scores")
    payload = native_view(mar, p, native["path"], meta["samples"])
    components = component_roster(p, pd.concat([mar, kin], ignore_index=True))
    targets = set(components.component) | {
        "PLSCR1",
        "LTB",
        "LTA",
        "LTBR",
        "FLT3",
        "CSF3",
        "CSF3R",
        "KITLG",
        "KIT",
    }
    with h5py.File(p["h5"]) as h:
        features = axis(h, "var")
    cat = catalog(p, features, targets, out)
    save(out / "payload.json", payload)
    components.to_csv(out / "components.tsv", sep="\t", index=False)
    mar.to_csv(out / "marrow_context.tsv.gz", sep="\t", index=False)
    save(
        out / "catalog.json",
        {
            f: sha(out / f)
            for f in [
                "transcript_evidence.tsv.gz",
                "components.tsv",
                "marrow_context.tsv.gz",
                "payload.json",
                "reference.json",
            ]
        },
    )
    unmapped = sorted(targets - set(cat.gene))
    names = table(p["appris.tsv"], header=None, dtype=str)
    catalog_ids = {f.split(":")[0] for f in features}
    audit = []
    for symbol in unmapped:
        ids = set(names.loc[names[0] == symbol, 1])
        audit.append(
            (
                symbol,
                "|".join(
                    sorted(set(components.loc[components.component == symbol, "role"]))
                ),
                "|".join(sorted(ids)),
                "|".join(sorted(ids & catalog_ids)),
            )
        )
    export(
        pd.DataFrame(
            audit, columns=["symbol", "roles", "appris_ids", "measured_id_conflicts"]
        ),
        out,
        "unassessed_symbols.tsv",
    )
    print("Unassessed symbols", len(targets - set(cat.gene)))


def quantities(p, groups, cat, out):
    with h5py.File(p["h5"]) as h:
        x = h["X"]
        obs = axis(h, "obs")
        v = axis(h, "var")
        require(
            np.array_equal(v[cat.column], (cat.ensembl + ":" + cat.transcript).values),
            "Feature swap",
        )
        maker = {"csr_matrix": csr_matrix, "csc_matrix": csc_matrix}[
            x.attrs["encoding-type"]
        ]
        counts = maker(
            (x["data"][:], x["indices"][:], x["indptr"][:]), shape=(len(obs), len(v))
        ).tocsr()
    require(
        np.isfinite(counts.data).all()
        and (counts.data >= 0).all()
        and (counts.data % 1 == 0).all(),
        "Unusable counts",
    )
    samples = pd.DataFrame(
        [x.removesuffix("-isoform").rsplit(".", 1) for x in obs],
        columns=["state", "donor"],
    )
    samples["cohort"] = samples.donor.map(groups)
    samples["library"] = np.asarray(counts.sum(axis=1, dtype=np.float64)).ravel()
    samples.to_csv(out / "source_observations.tsv", sep="\t", index=False)
    selected = samples.cohort.notna()
    samples = samples[selected].copy()
    require(
        (samples.library > 0).all()
        and not samples.duplicated(["state", "donor"]).any(),
        "Depth or donor-state mismatch",
    )
    sub = counts[samples.index, :][:, cat.column].astype("float64")
    # The five pooled HSC/MPPs are used only for the prior FLT3 comparison.
    pooled = read(p["rules.json"])["controls"][2]["states"]
    genes = pd.Index(sorted(cat.gene.unique()))
    code = genes.get_indexer(cat.gene)
    masks = {
        "total": np.ones(len(cat), bool),
        "escape": cat.nmd.eq("Not-NMD"),
        "retained": cat.proxy.eq("retained"),
        "mane": cat.MANE,
        "unknown": cat.proxy.eq("unknown"),
        "changed": cat.proxy.eq("reference differs"),
        "risk": cat.proxy.eq("NMD risk"),
    }
    keep = []
    for label, mask in masks.items():
        proj = csr_matrix(
            (np.asarray(mask, float), (np.arange(len(cat)), code)),
            shape=(len(cat), len(genes)),
        )
        mat = (sub @ proj).toarray()
        keep.append(mat)
    require(
        np.array_equal(keep[0], keep[2] + keep[4] + keep[5] + keep[6]),
        "Transcript conservation",
    )
    donor = (
        samples.reset_index(drop=True)
        .loc[samples.reset_index(drop=True).index.repeat(len(genes))]
        .reset_index(drop=True)
    )
    donor["gene"] = np.tile(genes, len(samples))
    for label, mat in zip(masks, keep):
        donor[label] = mat.ravel()
    pooled_rows = (
        donor[(donor.gene == "FLT3") & donor.state.isin(pooled)]
        .groupby(["donor", "cohort", "gene"], as_index=False)[["library", *masks]]
        .sum()
    )
    pooled_rows["state"] = " + ".join(pooled)
    donor = pd.concat([donor, pooled_rows], ignore_index=True)
    for label in masks:
        donor[label + "_cpm"] = 1e6 * donor[label] / donor.library
        if label != "total":
            donor[label + "_fraction"] = donor[label] / donor.total.replace(0, np.nan)
    donor["detected"] = donor.total > 0
    donor["uses_reference"] = donor.gene.isin(cat.loc[cat.uniprot.ne(""), "gene"])
    donor["has_mane"] = donor.gene.isin(cat.loc[cat.MANE, "gene"])
    for k, ok in [("retained", donor.uses_reference), ("mane", donor.has_mane)]:
        donor.loc[~ok, [k + "_fraction", k + "_cpm"]] = np.nan
    donor.to_csv(
        out / "donors.tsv.gz",
        sep="\t",
        index=False,
        float_format="%.10g",
        compression={"method": "gzip", "compresslevel": 3},
    )
    keys = ["state", "gene", "cohort"]
    metrics = [k for k in donor if k.endswith(("_cpm", "_fraction"))]
    g = donor.groupby(keys)
    means = g[metrics].mean()
    means["n_state"] = g.size()
    means["n_detected"] = g.detected.sum()
    means["reads"] = g.total.sum()
    for metric in [
        "retained_fraction",
        "retained_cpm",
        "mane_cpm",
        "mane_fraction",
        "escape_fraction",
    ]:
        n = g[metric].count()
        mu = means[metric]
        means[metric + "_lo"] = (mu * n - g[metric].max()) / (n - 1).where(n > 1)
        means[metric + "_hi"] = (mu * n - g[metric].min()) / (n - 1).where(n > 1)
    z = means.unstack("cohort")
    z.columns = ["_".join(t) for t in z.columns]
    z = z.reset_index()
    for m in metrics:
        z[m + "_delta"] = z[m + "_aged"] - z[m + "_young"]
        if m + "_lo_aged" in z:
            z[m + "_lodo_min"] = np.minimum(
                z[m + "_lo_aged"] - z[m + "_young"], z[m + "_aged"] - z[m + "_hi_young"]
            )
            z[m + "_lodo_max"] = np.maximum(
                z[m + "_hi_aged"] - z[m + "_young"], z[m + "_aged"] - z[m + "_lo_young"]
            )
    z = z.drop(columns=[c for c in z if "_lo_" in c or "_hi_" in c])
    z["rankable"] = (
        (z.n_detected_aged >= 3)
        & (z.n_detected_young >= 3)
        & z.retained_fraction_delta.notna()
        & ((z.unknown_fraction_aged == 0) & (z.unknown_fraction_young == 0))
    )
    z["shift_pp"] = 100 * z.retained_fraction_delta
    z["lodo_direction"] = (z.retained_fraction_lodo_min > 0) | (
        z.retained_fraction_lodo_max < 0
    )
    z["rank_magnitude"] = z.shift_pp.abs().where(z.rankable)
    exact_tests(z, donor)
    for drivers in transcript_drivers(sub, cat, samples, genes, code, out):
        z = z.merge(
            drivers[drivers.state.isin(z.state)],
            how="left",
            on=["state", "gene"],
            validate="1:1",
        )
    txcols = [c for c in z if c.startswith(("retaining_", "alternative_"))]
    z.loc[~((z.n_detected_aged > 0) & (z.n_detected_young > 0)), txcols] = np.nan
    z.to_csv(
        out / "all_state_components.tsv.gz", sep="\t", index=False, float_format="%.9g"
    )
    return z, donor


def controls(p, z, donor, out):
    source = table(p["prototype.tsv"])
    stats = []
    for r in source.itertuples():
        v = z[(z.gene == r.gene) & (z.state == r.state)]
        require(len(v) == 1, "Missing control state " + r.state)
        v = v.iloc[0]
        for name, native in [
            ("total_cpm", "all_isoform_CPM"),
            ("mane_cpm", "canonical_CPM"),
            ("mane_fraction", "canonical_fraction"),
            ("escape_cpm", "annotated_Not_NMD_CPM"),
            ("n_state", "donors_with_state"),
            ("n_detected", "donors_with_gene_counts"),
        ]:
            require(
                abs(v[name + "_" + r.cohort] - getattr(r, native)) < 1e-6,
                (
                    "Prototype mismatch",
                    r.gene,
                    r.state,
                    name,
                    v[name + "_" + r.cohort],
                    getattr(r, native),
                ),
            )
        for limit in ["min", "max"]:
            require(
                abs(
                    v["mane_cpm_lodo_" + limit]
                    - getattr(r, "canonical_delta_CPM_LODO_" + limit)
                )
                < 1e-6,
                "LODO mismatch",
            )
        stats.append(v)
    pd.DataFrame(stats).drop_duplicates(["gene", "state"]).to_csv(
        out / "controls.tsv", sep="\t", index=False
    )
    events = []
    for c in read(p["rules.json"])["controls"][:2]:
        for state in c["states"]:
            d = table(
                p[state],
                usecols=[
                    "Gene_Symbol",
                    "Isoform_1|Length",
                    "Isoform_2|Length",
                    "Feature",
                    "N_aged",
                    "N_young",
                    "DiffMeans_aged_m_young",
                    "ebayesPval",
                    "ebayesAdjPval",
                ],
            )
            match = d[
                (d.Gene_Symbol == c["gene"])
                & d["Isoform_1|Length"]
                .str.split("|", regex=False)
                .str[0]
                .isin([c["short"], c["reference"]])
                & d["Isoform_2|Length"]
                .str.split("|", regex=False)
                .str[0]
                .isin([c["short"], c["reference"]])
            ].copy()
            require(len(match) > 0, "No archived event " + state)
            match["state"] = state
            events.append(match)
    pd.concat(events).to_csv(out / "control_splicing.tsv", sep="\t", index=False)


def validate_files(out, manifest):
    for f, h in read(out / manifest).items():
        require(sha(out / f) == h, "Changed " + f)


def quantify(root):
    out = root / "isoforms"
    p, groups = verify(out, "isoforms")
    validate_files(out, "catalog.json")
    cat = table(out / "transcript_evidence.tsv.gz")
    z, donor = quantities(p, groups, cat, out)
    controls(p, z, donor, out)
    wanted = table(out / "controls.tsv")[["state", "gene"]]
    donor.merge(wanted, validate="m:1").to_csv(
        out / "control_donors.tsv", sep="\t", index=False
    )
    save(
        out / "quantified.json",
        {
            f: sha(out / f)
            for f in [
                "catalog.json",
                "expressed_transcripts.tsv.gz",
                "donors.tsv.gz",
                "source_observations.tsv",
                "all_state_components.tsv.gz",
                "controls.tsv",
                "control_donors.tsv",
                "control_splicing.tsv",
            ]
        },
    )


def associate(rows, z):
    """Left join all subunits and distinguish missing states from low depth."""
    x = rows.merge(
        z.rename(columns={"gene": "component"}),
        on=["state", "component"],
        how="left",
        validate="m:1",
    )
    require(len(rows) == len(x), "Lost component")
    x["rankable"] = x.rankable.eq(True)
    x["coverage"] = np.select(
        [
            ~x.component.isin(z.gene),
            ~x.state.isin(z.state),
            x.n_state_aged.isna() | x.n_state_young.isna(),
            (x.n_detected_young < 3) | (x.n_detected_aged < 3),
            ~x.rankable,
        ],
        [
            "no unambiguous measured gene",
            "state absent",
            "one group absent",
            "fewer than three positive donors per group",
            "reference or classification incomplete",
        ],
        default="assessed",
    )
    return x


def prioritize(rows):
    """Rank individual component shifts without assuming complex stoichiometry."""
    return rows[rows.rankable].sort_values(
        ["rank_magnitude", "native_magnitude", *KEY, "role", "component"],
        ascending=[False, False, True, True, True, True, True, True],
        kind="stable",
    )


def distinct_pairs(x, n=10):
    chosen = []
    genes = set()
    pairs = set()
    for i, r in prioritize(x).iterrows():
        k = (r.sender_state, r.receiver_state)
        if k in pairs or r.component in genes or r.rank_magnitude == 0:
            continue
        chosen.append(i)
        genes.add(r.component)
        pairs.add(k)
        if len(chosen) >= n:
            break
    return x.loc[chosen]


def export(x, out, name):
    x.to_csv(out / name, sep="\t", index=False, float_format="%.9g")


def attach(root):
    out = root / "isoforms"
    validate_files(out, "quantified.json")
    validate_files(out, "catalog.json")
    p, _ = verify(out, "isoforms")
    z = pd.read_csv(out / "all_state_components.tsv.gz", sep="\t")
    components = table(out / "components.tsv")
    cols = [
        "sender",
        "receiver",
        "ligand",
        "receptor",
        "role",
        "gene",
        "state_checked",
        "tested",
        "event_altered",
        "isoform_altered",
        "switch",
        "largest_dpsi",
    ]
    old = pd.read_csv(p["overlay"], sep="\t", usecols=cols).rename(
        columns=dict(
            sender="sender_state",
            receiver="receiver_state",
            gene="component",
            state_checked="state",
        )
    )
    old["role"] = old.role.replace(
        dict(ligand="sender", receptor="receiver", downstream="response")
    )
    original = read(out / "payload.json")
    th = original["display_filter"]
    summary = {}
    for mode in ["marrow", "kinnex"]:
        native, report = checked_edges(root, mode)
        if mode == "marrow":
            x = pd.read_csv(
                out / "marrow_context.tsv.gz", sep="\t", dtype={"figure3_arrow": str}
            ).fillna({"figure3_arrow": ""})
            require(native[KEY].equals(x[KEY]), "Context mismatch")
        else:
            x = native.copy()
            x["display_pass"] = (
                (x.fdr <= th["fdr"])
                & (x.log2fc.abs() >= th["min_abs_delta_score"])
                & (x[["n_case", "n_control"]].min(axis=1) >= th["min_observed_donors"])
                & (x.sender_state.map(lineage) != x.receiver_state.map(lineage))
            )
            x["figure3_arrow"] = ""
        st = ["Osteoblast", "Stromal Vascular"]
        x["stromal"] = x.sender_state.isin(st) | x.receiver_state.isin(st)
        x["edge_id"] = [mode + "-" + str(i + 1) for i in range(len(x))]
        x["native_magnitude"] = x.display_delta.abs()
        direct = x[
            [
                "edge_id",
                *KEY,
                "display_pass",
                "figure3_arrow",
                "stromal",
                "display_delta",
                "native_magnitude",
                "fdr",
            ]
        ].merge(components[components.role != "response"], on=KEY[2:], how="left")
        require(
            direct.component.notna().all()
            and direct.groupby("edge_id").role.nunique().eq(2).all(),
            "Incomplete complex",
        )
        direct["state"] = np.where(
            direct.role == "sender", direct.sender_state, direct.receiver_state
        )
        d = associate(direct, z)
        if mode == "marrow":
            keys = [*KEY, "role", "component", "state"]
            original_direct = old[old.role != "response"]
            d = d.merge(
                original_direct, on=keys, how="left", validate="1:1", indicator=True
            )
            require(
                d._merge.eq("both").sum() == len(original_direct),
                "Archived component mismatch",
            )
            d = d.drop(columns="_merge")
        export(d, out, mode + "_direct.tsv.gz")
        # Keep the complete target map once per receptor-state and LR combination.
        resp = (
            x[KEY[1:]]
            .drop_duplicates()
            .merge(components[components.role == "response"], on=KEY[2:])
        )
        resp["state"] = resp.receiver_state
        resp = associate(resp, z)
        export(resp, out, mode + "_response.tsv.gz")
        counts = (
            d.groupby("edge_id")
            .rankable.agg(["size", "sum"])
            .rename(columns={"size": "subunits", "sum": "assessed_subunits"})
        )
        top = prioritize(d).drop_duplicates("edge_id")
        x = x.join(counts, on="edge_id").merge(
            top[
                [
                    "edge_id",
                    "role",
                    "component",
                    "shift_pp",
                    "retained_cpm_delta",
                    "lodo_direction",
                ]
            ],
            on="edge_id",
            how="left",
            validate="1:1",
        )
        require(
            len(x) == report["candidates"] and x.assessed_subunits.notna().all(),
            "Edge retention",
        )
        export(x, out, mode + "_annotated.tsv.gz")
        eligible = d[d.display_pass]
        ranks = prioritize(eligible)
        export(ranks, out, mode + "_ranked.tsv.gz")
        picked = distinct_pairs(
            eligible[eligible.stromal] if mode == "marrow" else eligible
        )
        export(picked, out, mode + "_selected.tsv")
        summary[mode] = dict(
            candidates=len(x),
            passing=int(x.display_pass.sum()),
            assessed_passing=ranks.edge_id.nunique(),
            stromal_passing=eligible[eligible.stromal].edge_id.nunique(),
            stromal_assessed=ranks[ranks.stromal].edge_id.nunique(),
            fully_assessed=int(
                ((x.subunits == x.assessed_subunits) & x.display_pass).sum()
            ),
            response_records=len(resp),
            LTB_edges=d[d.component == "LTB"].edge_id.nunique(),
            PLSCR1_edges=d[d.component == "PLSCR1"].edge_id.nunique(),
        )
        if mode == "marrow":
            arrows = []
            for name, r in d[d.figure3_arrow != ""].groupby("figure3_arrow"):
                t = prioritize(r)
                anchor = r.sort_values(
                    ["native_magnitude", "ligand", "receptor"],
                    ascending=[False, True, True],
                ).iloc[0]
                item = next(
                    v["data"]
                    for v in original["elements"]
                    if v["data"].get("source") == "state::" + anchor.sender_state
                    and v["data"].get("target") == "state::" + anchor.receiver_state
                )
                row = dict(
                    arrow=name,
                    sender=anchor.sender_state,
                    receiver=anchor.receiver_state,
                    direction=item["direction"],
                    pair_delta=item.get("delta_score"),
                    native_LRs=r.edge_id.nunique(),
                    assessed_LRs=t.edge_id.nunique(),
                    anchor_ligand=anchor.ligand,
                    anchor_receptor=anchor.receptor,
                )
                if len(t):
                    row.update(t.iloc[0].to_dict())
                arrows.append(row)
            require(len(arrows) == 12, "Figure 3 arrow count")
            export(pd.DataFrame(arrows), out, "figure3_arrows.tsv")
    save(out / "summary.json", summary)
    save(
        out / "integrity.json",
        {
            f.name: sha(f)
            for f in sorted(out.iterdir())
            if f.is_file() and f.name != "integrity.json"
        },
    )
    print(summary)


def annotate(root):
    prepare(root)
    quantify(root)
    attach(root)


def exact_tests(z, donor):
    """Unadjusted-for-covariates exact two-sided donor-label sensitivity test."""
    from itertools import combinations

    pivot = donor.pivot(
        index=["state", "gene"], columns=["cohort", "donor"], values="retained_fraction"
    )
    a = pivot.reindex(pd.MultiIndex.from_frame(z[["state", "gene"]]))
    y = a["young"].to_numpy()
    b = a["aged"].to_numpy()
    p = np.full(len(z), np.nan)
    for ny, na in (
        z.loc[z.rankable, ["n_detected_young", "n_detected_aged"]]
        .drop_duplicates()
        .astype(int)
        .values
    ):
        mask = z.rankable & (z.n_detected_young == ny) & (z.n_detected_aged == na)
        v = np.hstack([y[mask], b[mask]])
        v = v[np.isfinite(v)].reshape(mask.sum(), ny + na)
        perms = np.full((math.comb(ny + na, ny), ny + na), 1 / na)
        for i, cols in enumerate(combinations(range(na + ny), ny)):
            perms[i, list(cols)] = -1 / ny
        stat = np.abs(v @ perms.T)
        require(
            np.allclose(stat[:, 0], z.loc[mask, "rank_magnitude"] / 100),
            "Unmatched permutation",
        )
        p[mask] = (stat >= stat[:, [0]] - 1e-12).mean(axis=1)
    ok = np.isfinite(p)
    require(np.array_equal(ok, z.rankable), "Missing tests")
    ordered = np.argsort(p)[: ok.sum()]
    adj = np.full(len(z), np.nan)
    adj[ordered] = np.minimum.accumulate(
        (p[ordered] * len(ordered) / np.arange(1, len(ordered) + 1))[::-1]
    )[::-1]
    z["fraction_exact_p"] = p
    z["fraction_global_BH"] = adj
    z["min_group_reads"] = z[["reads_young", "reads_aged"]].min(axis=1)
    z["lodo_floor_pp"] = np.where(
        z.lodo_direction,
        100
        * z[["retained_fraction_lodo_min", "retained_fraction_lodo_max"]]
        .abs()
        .min(axis=1),
        0.0,
    )
    z.loc[~z.rankable, "lodo_floor_pp"] = np.nan


def transcript_drivers(sub, cat, samples, genes, code, out):
    """Attribute shifts to transcripts. Donor denominators include every isoform."""
    rows = []
    for state, group in samples.reset_index(drop=True).groupby("state"):
        for cohort, g in group.groupby("cohort"):
            x = sub[g.index].tocoo()
            gi = code[x.col]
            totals = np.zeros((len(g), len(genes)))
            np.add.at(totals, (x.row, gi), x.data)
            n = (totals > 0).sum(axis=0)
            idx = np.unique(x.col)
            share = (
                np.bincount(
                    x.col, weights=x.data / totals[x.row, gi], minlength=len(cat)
                )[idx]
                / n[code[idx]]
            )
            cpm = np.bincount(
                x.col,
                weights=1e6 * x.data / g.library.values[x.row],
                minlength=len(cat),
            )[idx] / len(g)
            rows.append(
                pd.DataFrame(
                    dict(
                        state=state,
                        cohort=cohort,
                        column=cat.column.values[idx],
                        gene=genes[code[idx]],
                        isoform_fraction=share,
                        cpm=cpm,
                    )
                )
            )
    d = pd.concat(rows, ignore_index=True)
    k = ["state", "gene", "cohort"]
    require(
        np.allclose(d.groupby(k).isoform_fraction.sum(), 1),
        "Transcript fractions do not sum to one",
    )
    export(d, out, "expressed_transcripts.tsv.gz")
    a = d.pivot(
        index=["state", "gene", "column"], columns="cohort", values="isoform_fraction"
    )
    e = (
        a.fillna(0)
        .reset_index()
        .merge(
            cat[
                [
                    "column",
                    "transcript",
                    "proxy",
                    "aa",
                    "nmd",
                    "altered_or_unmatched_features",
                ]
            ],
            on="column",
            validate="m:1",
        )
    )
    e["tx_delta_pp"] = 100 * (e.aged - e.young)
    e["abs_pp"] = e.tx_delta_pp.abs()
    for name, mask in [
        ("retaining", e.proxy == "retained"),
        ("alternative", e.proxy != "retained"),
    ]:
        q = (
            e[mask]
            .sort_values(["abs_pp", "transcript"], ascending=[False, True])
            .drop_duplicates(["state", "gene"])
        )
        yield q[
            [
                "state",
                "gene",
                "transcript",
                "tx_delta_pp",
                "aa",
                "nmd",
                "altered_or_unmatched_features",
            ]
        ].rename(columns=lambda c: c if c in ["state", "gene"] else name + "_" + c)
