"""One-condition inference with an annotated transcript catalog and no reference cohort."""

from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy.sparse import load_npz

if __package__:
    from . import isoComm_network as n
else:
    import isoComm_network as n
c, m = n.c, n.m


class Cohort(m.Study):
    def __init__(self, folder):
        files = [
            "architecture.tsv.gz",
            "interfaces.tsv.gz",
            "interactions.tsv",
            "roles.tsv.gz",
            "counts.npz",
            "observations.tsv",
            "transcripts.tsv",
        ]
        manifest = c.read(folder / "manifest.json")
        c.require(
            all(c.sha(folder / k) == manifest[k] for k in files),
            "single input mismatch",
        )
        self.lr = c.table(folder / "interactions.tsv")
        self.roles = c.table(folder / "roles.tsv.gz")
        c.require(
            np.array_equal(self.lr.interaction, np.arange(len(self.lr)))
            and set(self.lr.interaction) == set(self.roles.interaction),
            "LR mismatch",
        )
        for side in ["ligand", "receptor"]:
            by = (
                self.roles[self.roles.role == side]
                .groupby("interaction")
                .gene.agg(tuple)
            )
            c.require(
                all(
                    by.get(i) == c.scoring.split_complex(v)
                    for i, v in enumerate(self.lr[side])
                ),
                "subunits",
            )
        t = self.t = c.table(folder / "architecture.tsv.gz", low_memory=False)
        axes = c.table(folder / "transcripts.tsv")
        c.require(
            t[axes.columns].equals(axes)
            and set(axes.columns) == {"column", "gene", "ensembl", "transcript"}
            and t.column.is_unique,
            "transcript mismatch",
        )
        for key in [
            "recognition",
            "anchoring",
            "transduction",
            "trafficking",
            "identity",
            "effector",
            "reference_recognition",
        ]:
            t[key] = pd.to_numeric(t[key])
            c.require(
                t[key].isna().equals(t.uniprot.eq(""))
                and t[key].dropna().between(0, 1).all(),
                key,
            )
        obs = c.table(folder / "observations.tsv", dtype=str)
        c.require(
            set(obs.columns) == {"state", "donor"}
            and not obs.duplicated().any()
            and (obs != "").all().all(),
            "observation mismatch",
        )
        self.x = load_npz(folder / "counts.npz").tocsr().astype(float)
        x = self.x
        c.require(
            x.shape == (len(obs), len(t))
            and x.has_canonical_format
            and np.isfinite(x.data).all()
            and (x.data >= 0).all()
            and (x.data % 1 == 0).all(),
            "raw counts",
        )
        self.s = pd.Index(sorted(obs.state.unique()))
        self.g = pd.Index(sorted(self.roles.gene.unique()))
        donors = pd.Index(sorted(obs.donor.unique()))
        self.states = self.s.get_indexer(obs.state)
        self.donors = donors.get_indexer(obs.donor)
        self.groupcode = self.g.get_indexer(t.gene)
        c.require(self.groupcode.min() >= 0, "unmapped gene")
        self.v = {
            "states": np.array(self.s, dtype=str),
            "donors": np.array(donors, dtype=str),
        }
        self.genes = t.groupby("gene", sort=False).indices
        self.link = c.table(folder / "interfaces.tsv.gz")
        self.inc = {
            (gene, partner): d
            for (gene, partner), d in self.link.groupby(["gene", "partner"])
        }
        genes, _, totals, _, ok = c.partition(x, t)
        self.depth = self.project(np.ones(len(t)))
        c.require(
            np.array_equal(self.depth[:, self.g.get_indexer(genes)], totals),
            "depth discrepancy",
        )
        self.present = np.zeros((len(self.s), len(donors), len(self.g)), bool)
        self.present[
            self.states[:, None], self.donors[:, None], self.g.get_indexer(genes)
        ] = ok


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    d = Cohort(a.folder)
    n.single(d, np.ones(len(d.v["donors"]), bool), a.output)
    c.write(pd.DataFrame({"gene": d.g}), a.output / "pathway_axis.tsv")
    c.save(
        a.output / "provenance.json",
        {
            "inputs": c.read(a.folder / "manifest.json"),
            "code": {
                Path(f).name: c.sha(f)
                for f in [__file__, m.__file__, n.__file__, c.__file__]
            },
        },
    )


if __name__ == "__main__":
    main()
