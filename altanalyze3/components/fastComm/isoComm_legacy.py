"""isoComm: native fastComm replay, transcript evidence and network annotation.

Use a frozen project specification to keep the native and isoform cohorts separate.
The snapshot command reads only reference artifacts, never candidate outputs.
"""

import argparse
import hashlib
import json
from pathlib import Path
import gzip
import numpy as np
import pandas as pd
import h5py

KEY = ["sender_state", "receiver_state", "ligand", "receptor"]
SCORE = "lr_expression_score"
PIN = {
    "benchmark.py": "2d897daad09980666741ee750286182f41bfad48a59578fd5108f118bd314cea",
    "scoring.py": "6898fc6c5197010eaeeed886b02384d6071b2a15c631e3dbcf5ff00f35895244",
    "api.py": "3e14264112a1f9a2ddc491de5dca74187c5a6d949993f76ec7dd07efc5127473",
    "cli.py": "d718be939f6f2f97961a12feb174728d0c68e2bb46b6099a94369f975f2cd870",
    "sample_pseudobulk.py": "01769e76e83ef9579d613b0d47d938986fc5c0563b0d54335b4ec4fb57bcd136",
    "lr": "d2c80410de36a9e2d1778294244890e48bb45342e5c7ee26ed0528f41a048fc3",
}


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


def labels(ds):
    if isinstance(ds, h5py.Dataset):
        return ds.asstr()[:]
    codes = ds["codes"][:]
    require((codes >= 0).all(), "Missing category")
    return ds["categories"].asstr()[:][codes]


def roster(samples, genes, expected):
    for name, actual in [("obs", samples), ("var", genes)]:
        require(
            list(actual) == list(expected[name]), "Ordered identity mismatch: " + name
        )


def source_paths(root, mode, resources=None):
    f = root / "Figure3_aging_20261021/fastcomm"
    n = root / "Figure5/5I_niche_native_extension_20261025"
    code = f / "code_run/altanalyze3/components/fastComm"
    paths = {x: code / x for x in PIN if x != "lr"}
    paths["lr"] = (
        code
        / "training_data/processed/upstream/cellchat_nichenet_human/ligand_receptor.tsv"
    )
    paths["roles"] = n / "NATIVE_OVERLAY_COHORT_ROLES.json"
    paths["meta"] = root.parent / "mds_metadata_bam_fixed.txt"
    if mode == "isoforms":
        paths.update(
            fasta=root.parent / "gff-output/protein_sequences.fasta.gz",
            response=paths["lr"].with_name("response_signatures.tsv"),
            overlay_code=n
            / "native_overlay_code/altanalyze3/components/fastComm/isoform_overlay.py",
            h5=root.parent / "isoform_combined_pseudo_cluster_counts-filtered.h5ad",
            protein=root.parent / "gff-output/protein_summary.txt",
            symbol=root
            / "young-aged_covariate_diff/diff-covariate-isoform/young-aged-HSC-1_stats-annotated.txt",
            payload=n
            / "native_role_gradient_shared_edge_revision_20261025/current_node34_v9/payloads/aged_vs_young_communication_full.json",
            overlay=n
            / "fastcomm/aged_vs_young/baseline/native_isoform_overlay/overlay_components_significant_edges.tsv",
            aliases=n / "VERIFIED_ADDITIVE_SYMBOL_MAP_v2.tsv",
        )
        for key, pattern in [
            (
                "LTB",
                "3H_communication_isoform_examples_reviewed_20261024/genes/LTB_Pro-B-Early-cycling",
            ),
            ("FLT3", "HSC-MPP_pooled_FLT3_isv_protein_20261212/FLT3_top3"),
        ]:
            paths[key] = f.parent / pattern / "protein/results/feature_projections.tsv"
        for st in [
            "preNeu",
            "Myeloid intermediate 2",
            "LMPP-1-cycling",
            "Pro-B-Early-cycling",
        ]:
            paths[st] = (
                root
                / "young-aged_covariate_diff/dPSI-covariate-events"
                / ("young-aged-" + st + "_stats-annotated.txt")
            )
        for file in ["appris.tsv", "reviewed.json.gz", "prototype.tsv", "rules.json"]:
            paths[file] = (resources or Path(__file__).resolve().parent) / file
        return paths
    if mode == "marrow":
        d = n / "fastcomm/aged_vs_young"
        b = d / "baseline"
        paths.update(
            h5=d / "source_full_gene.h5ad",
            input=d / "INPUTS_VALIDATED.json",
            contract=b / "EXECUTION_CONTRACT.json",
            cov=b / "covariates.tsv",
            ref=b / "rescored/split_scores_long.tsv",
            pass1=b / "pass1/split_scores_long.tsv",
            diff=b / "differential/aged_vs_young/DEGs/DEG_detailed_aged_vs_young.tsv",
        )
    else:
        d = f / "kinnex_aged_vs_young"
        b = d / "rescored"
        paths.update(
            h5=d / "kinnex_young_aged_gene_log1pcp10k.h5ad",
            input=d / "input_manifest.json",
            contract=f / "run_fastcomm_rescored.sh",
            cov=d / "donor_age_covariates.tsv",
            ref=b / "fastcomm_per_donor/split_scores_long.tsv",
            pass1=d / "nocap/fastcomm_per_donor/split_scores_long.tsv",
            diff=b
            / "cell_communication/aged_vs_young/aged_vs_young/DEGs/DEG_detailed_aged_vs_young.tsv",
        )
    paths.update(
        candidate=b / "candidate_edges.tsv",
        check=b / "rescore_check.json",
        pb=b
        / (
            "communication_pseudobulk.h5ad"
            if mode == "marrow"
            else "cell_communication_pseudobulk.h5ad"
        ),
    )
    if mode == "marrow":
        # The reference graph is replayed from its native donor checkpoint.
        del paths["h5"]
    return paths


def check_inputs(p, mode):
    roles = read(p["roles"])["aged_vs_young"]
    if mode == "marrow":
        q = read(p["input"])
        groups = roles["fastcomm_samples"]
        require(
            q["status"].startswith("PASS")
            and q["comparison"]["donors"] == groups
            and not q["removed_required_donors"]
            and not q["removed_source_genes"],
            "Source coverage",
        )
        contract = read(p["contract"])
        require(
            contract["lr_source_sha256"] == PIN["lr"]
            and contract["task"]["donors"] == groups
            and contract["settings"] == dict(name="baseline", min_cells=5, min_lr=0.2),
            "Source settings",
        )
        with h5py.File(p["pb"]) as h:
            require(set(labels(h["obs/Sample"])) == set(groups), "Marrow donors")
            return axis(h, "obs"), axis(h, "var"), groups
    with h5py.File(p["h5"]) as h:
        obs = axis(h, "obs")
        var = axis(h, "var")
        require(tuple(h["X"].attrs["shape"]) == (len(obs), len(var)), "Matrix axes")
        if mode == "isoforms":
            groups = {
                d: g
                for g, k in [("aged", "case"), ("young", "control")]
                for d in roles["long_read_" + k + "_donors"]
            }
            meta = table(p["meta"], dtype=str)
            actual = {
                (u.strip(), g.strip())
                for u, g in zip(meta.uid, meta.groups)
                if g.strip() in ("aged", "young")
            }
            require(
                set(groups.items()) == actual,
                ("Metadata mismatch", actual ^ set(groups.items())),
            )
            require(
                set(groups)
                <= {s.removesuffix("-isoform").rsplit(".", 1)[1] for s in obs},
                "Missing long-read donor",
            )
        else:
            q = read(p["input"])
            groups = {x["uid"]: x["group"] for x in q["libraries"]}
            counts = {x["uid"]: x["cells"] for x in q["libraries"]}
            require(len(var) == q["symbols"] and len(obs) == q["cells"], "KINNEX shape")
            cov = table(p["cov"])
            require(
                cov.Sample.is_unique and dict(zip(cov.Sample, cov.Condition)) == groups,
                "Donor labels",
            )
            ids = labels(h["obs/Sample"])
            require(pd.Series(ids).value_counts().to_dict() == counts, "Sample counts")
            require(
                set(zip(ids, labels(h["obs/age_group"]))) == set(groups.items()),
                "Cohort labels",
            )
            cand = table(p["candidate"])
            require(
                not cand.duplicated(KEY).any() and not cand[KEY].eq("").any().any(),
                "Candidate keys",
            )
            require(
                read(p["check"])["missing_after_rescoring"] == 0, "Reference pass 2"
            )
    return obs, var, groups


def snapshot(root, mode, out, resources=None):
    out.mkdir(parents=True, exist_ok=False)
    p = source_paths(root, mode, resources)
    info = {}
    for key, path in p.items():
        print("Reference", key, path, flush=True)
        info[key] = {
            "path": str(path),
            "sha256": sha(path),
            "size": path.stat().st_size,
            "mtime_ns": path.stat().st_mtime_ns,
        }
        if key in PIN:
            require(info[key]["sha256"] == PIN[key], key)
    obs, var, groups = check_inputs(p, mode)
    with gzip.open(out / "axes.json.gz", "wt") as handle:
        json.dump({"obs": obs.tolist(), "var": var.tolist()}, handle)
    save(
        out / "reference.json",
        dict(sources=info, mode=mode, groups=groups, axes=sha(out / "axes.json.gz")),
    )
    print("SNAPSHOT", mode, len(obs), len(var), groups)


def verify(out, mode):
    q = read(out / "reference.json")
    require(
        q["mode"] == mode and sha(out / "axes.json.gz") == q["axes"],
        "Invalid reference",
    )
    p = {k: Path(v["path"]) for k, v in q["sources"].items()}
    for k, v in q["sources"].items():
        st = p[k].stat()
        require(
            (st.st_size, st.st_mtime_ns) == (v["size"], v["mtime_ns"]),
            f"Changed source {k}",
        )
        require(
            sha(p[k]) == v["sha256"] == PIN.get(k, v["sha256"]), f"Hash mismatch {k}"
        )
    obs, var, groups = check_inputs(p, mode)
    with gzip.open(out / "axes.json.gz", "rt") as handle:
        roster(obs, var, json.load(handle))
    require(groups == q["groups"], "Changed groups")
    return p, groups


def compare_scores(original, actual):
    keys = ["split"] + KEY
    for d in [original, actual]:
        require(
            not d.duplicated(keys).any() and not d[keys].eq("").any().any(),
            "Duplicate or empty edge",
        )
        require(np.isfinite(d[SCORE]).all(), "Nonfinite fastComm score")
    a, b = [d.set_index(keys)[SCORE].sort_index() for d in [original, actual]]
    require(a.index.equals(b.index), "Donor-edge roster mismatch")
    error = float((a - b).abs().max())
    require(error <= 1e-10, f"Native fastComm mismatch {error}")
    return error


def replay(out, mode):
    from altanalyze3.components.fastComm import (
        benchmark as bm,
        sample_pseudobulk as pb,
        scoring,
        api,
    )
    import anndata as ad

    require(mode in ("marrow", "kinnex"), "Select native assay")
    for m in (bm, pb, scoring, api):
        require(sha(m.__file__) == PIN[Path(m.__file__).name], "Native module changed")
    p, groups = verify(out, mode)
    cov = table(p["cov"])
    require(
        cov.Sample.is_unique and dict(zip(cov.Sample, cov.Condition)) == groups,
        "Covariate mismatch",
    )
    ref = table(p["ref"], usecols=["split", *KEY, SCORE])
    cand = table(p["candidate"])
    require(
        set(ref.split) == set(groups) and not cand.duplicated(KEY).any(),
        "Sample or edge roster",
    )
    require(
        set(map(tuple, ref[KEY].drop_duplicates().values))
        == set(map(tuple, cand[KEY].values)),
        "Missing candidates",
    )
    require(len(ref) == read(p["check"])["rescored_records"], "Wrong donor edge count")
    saved = ad.read_h5ad(p["pb"])
    keys = ["split"] + KEY
    allowed = set(zip(saved.obs.Sample.astype(str), saved.obs.cell_type.astype(str)))
    sizes = cand.receiver_state.value_counts().to_dict()
    expected = sum(sizes[r] for s, r in allowed)
    require(
        expected == len(ref) and set(zip(ref.split, ref.receiver_state)) == allowed,
        "Donor/receiver coverage",
    )
    require(
        not ref.duplicated(keys).any() and np.isfinite(ref[SCORE]).all(),
        "Invalid reference",
    )
    report = {
        "mode": mode,
        "samples": groups,
        "candidates": len(cand),
        "records": len(ref),
        "reference": sha(out / "reference.json"),
    }
    if mode == "kinnex":
        state = "cell_state"
        native = out / "native"
        native.mkdir(exist_ok=True)
        rebuilt, _ = pb.build_candidate_edges(
            p["pass1"], p["h5"], native / "candidates.tsv", state, "Sample", 5
        )
        require(
            rebuilt[KEY].reset_index(drop=True).equals(cand[KEY]),
            "Native candidate order or identity mismatch",
        )
        params = bm.FastCommBenchmarkParams(
            h5ad=p["h5"],
            output_dir=native,
            state_key=state,
            split_key="Sample",
            lr_table=p["lr"],
            response_matrix=None,
            lr_sources=["CellChatDB"],
            species="human",
            min_cells=5,
            min_lr_expression_score=0.2,
            max_lr_candidates_per_state_pair=0,
            candidate_edges=native / "candidates.tsv",
        )
        bm.run_benchmark(params)
        scores = native / "split_scores_long.tsv"
        report["max_score_error"] = compare_scores(
            ref, table(scores, usecols=keys + [SCORE])
        )
        report["start"] = "archived pass 1 + original full gene matrix"
    else:
        scores = p["ref"]
        report["start"] = "archived native donor scores"
    a, summary = pb.build_sample_pseudobulk(scores, out / "replayed.h5ad", score=SCORE)
    require(
        a.obs_names.equals(saved.obs_names) and a.var_names.equals(saved.var_names),
        "Native pseudobulk axes",
    )
    delta = (a.X - saved.X).tocsr()
    report["max_pseudobulk_error"] = float(np.abs(delta.data).max(initial=0))
    require(
        report["max_pseudobulk_error"] <= 1e-7 and not summary["collapsed_duplicates"],
        "Pseudobulk mismatch",
    )
    d = table(p["diff"])
    require(
        not d.duplicated(["population", "gene"]).any()
        and np.isfinite(d[["log2fc", "pval", "fdr"]]).all().all(),
        "Native differential",
    )
    ref["age"] = ref.split.map(groups)
    # Archived cellHarmony _extract_expression_matrix treats max <= 20 as logged.
    # Its displayed means are log2(mean(expm1(score))+1), even for fastComm.
    # Keep both raw and reported scales. Moderated tests operate on raw scores.
    require(ref[SCORE].max() <= 20 and ref[SCORE].min() >= 0, "Unexpected native scale")
    ref["linear_native"] = np.expm1(ref[SCORE])
    agg = ref.groupby(KEY + ["age"])[SCORE].agg(["mean", "size"]).unstack()
    agg.columns = ["_".join(i) for i in agg.columns]
    display = np.log2(1 + ref.groupby(KEY + ["age"]).linear_native.mean().unstack())
    agg = agg.join(display.add_prefix("display_"))
    allrows = cand.merge(agg.reset_index(), how="left", on=KEY, validate="1:1")
    allrows["gene"] = (
        allrows.sender_state + "|" + allrows.ligand + "->" + allrows.receptor
    )
    allrows["population"] = allrows.receiver_state
    x = allrows.merge(
        d, how="left", on=["gene", "population"], validate="1:1", indicator=True
    )
    hit = x._merge.eq("both")
    require(hit.sum() == len(d), "Unmapped reported test")
    for col, g in [("case", "aged"), ("control", "young")]:
        require(
            np.allclose(
                x.loc[hit, "display_" + g], x.loc[hit, col + "_mean_expr"], atol=2e-6
            )
            and (x.loc[hit, "size_" + g] == x.loc[hit, "n_" + col]).all(),
            "Native donor/mean mismatch " + g,
        )
    x["observed_delta"] = x.mean_aged - x.mean_young
    x["display_delta"] = x.display_aged - x.display_young
    require(
        np.allclose(x.loc[hit, "display_delta"], x.loc[hit, "log2fc"], atol=2e-6),
        "Native delta mismatch",
    )
    x["reported_native"] = hit
    x.drop(columns="_merge").to_csv(out / "edges.tsv.gz", sep="\t", index=False)
    report.update(
        reported=len(d), edges_sha256=sha(out / "edges.tsv.gz"), status="PASS"
    )
    save(out / "parity.json", report)
    print(report)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["snapshot", "replay", "annotate", "render"])
    parser.add_argument("mode", choices=["marrow", "kinnex", "isoforms"])
    parser.add_argument("--analysis", type=Path, default=Path.cwd().parents[1])
    parser.add_argument("--output", type=Path, default=Path.cwd())
    parser.add_argument(
        "--resources",
        type=Path,
        help="Directory containing pinned reference extracts and control definitions",
    )
    a = parser.parse_args()
    if a.action in ("annotate", "render") and a.mode != "isoforms":
        parser.error("Use isoforms for the joint analysis")
    out = a.output.resolve() / a.mode
    if a.action == "snapshot":
        snapshot(
            a.analysis.resolve(),
            a.mode,
            out,
            a.resources.resolve() if a.resources else None,
        )
    elif a.action == "replay":
        replay(out, a.mode)
    elif a.action == "annotate":
        if __package__:
            from .isoComm_evidence import annotate
        else:
            from isoComm_evidence import annotate
        annotate(a.output.resolve())
    else:
        if __package__:
            from .isoComm_plot import render
        else:
            from isoComm_plot import render
        render(a.output.resolve())


if __name__ == "__main__":
    main()
