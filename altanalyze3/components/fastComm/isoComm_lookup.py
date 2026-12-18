"""Optional post-freeze queries. No query can change discovery or its correction families."""

import argparse
from pathlib import Path
import pandas as pd
import numpy as np

if __package__:
    from .isoComm_report import validate, core
else:
    from isoComm_report import validate, core


def lookup(root, genes, out):
    meta = validate(root)
    base = root / "inventory"
    frozen = root / "discovery"
    roles = core.table(base / "roles.tsv.gz")
    roles = roles[roles.gene.isin(genes)]
    cat = core.table(base / "interactions.tsv")
    z = core.table(frozen / "all_components.tsv.gz")
    z.insert(0, "component_rank", np.arange(1, len(z) + 1))
    e = core.table(frozen / "integrated.tsv.gz")
    e.insert(0, "edge_rank", np.arange(1, len(e) + 1))
    coverage = core.table(frozen / "coverage.tsv.gz")
    obs = core.table(base / "observations.tsv")
    design = obs[obs.group != ""].drop_duplicates("donor").set_index("donor").group
    v = np.load(base / "measurements.npz")
    stats = []
    for gene in sorted(set(genes)):
        cols = np.flatnonzero(v["genes"] == gene)
        if not len(cols):
            continue
        mat = v["coverage"][:, :, cols[0]]
        for i, state in enumerate(v["states"]):
            d = dict(state=state, gene=gene)
            for arm in meta["contrast"]:
                x = mat[i, design.loc[list(v["donors"])].values == arm]
                for reason, k in enumerate(
                    [
                        "state_absent",
                        "unmapped",
                        "zero_counts",
                        "unclassified",
                        "measured",
                    ]
                ):
                    d[arm + "_" + k] = int((x == reason).sum())
            stats.append(d)
    summary = []
    for gene in sorted(set(genes)):
        g = roles[roles.gene == gene]
        s = z[z.gene == gene]
        direct = e[e.interaction.isin(g[g.role != "response"].interaction)]
        r = e[
            e.interaction.isin(g[g.role == "response"].interaction)
            & e.receiver.isin(s.state)
        ]
        summary.append(
            dict(
                gene=gene,
                roles="|".join(sorted(set(g.role))),
                tested_states=len(s),
                best_component_rank=s.component_rank.min(),
                component_tests=len(z),
                direct_edges=len(direct),
                best_direct_rank=direct.edge_rank.min(),
                edge_tests=len(e),
                response_edges_with_target_data=len(r),
            )
        )
    out.mkdir(parents=True, exist_ok=False)
    core.write(pd.DataFrame(summary), out / "lookup.tsv")
    core.write(pd.DataFrame(stats), out / "support.tsv")
    core.write(z[z.gene.isin(genes)], out / "components.tsv")
    core.write(
        roles.merge(cat, on="interaction").merge(
            coverage.assign(
                assessed_combinations=coverage.combinations.where(
                    (coverage.n_case >= 3) & (coverage.n_reference >= 3), 0
                )
            )
            .groupby("interaction")
            .assessed_combinations.sum(),
            on="interaction",
            how="left",
        ),
        out / "role_catalog.tsv",
    )
    matches = roles.merge(e, on="interaction", suffixes=("_prior", ""))
    core.write(matches, out / "matched_edges.tsv.gz")
    tx = core.table(base / "transcript_evidence.tsv.gz")
    core.write(tx[tx.gene.isin(genes)], out / "transcripts.tsv")
    core.save(
        out / "query.json", dict(genes=genes, frozen=core.sha(frozen / "frozen.json"))
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("genes", nargs="+")
    a = p.parse_args()
    lookup(a.root, a.genes, a.output)


if __name__ == "__main__":
    main()
