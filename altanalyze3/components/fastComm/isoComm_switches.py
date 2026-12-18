"""Rank age contrasts in interaction-capable isoform pools in mixed-assay edges."""

import argparse
from itertools import combinations
from math import comb
from pathlib import Path

import numpy as np
import pandas as pd

if __package__:
    from . import isoComm_mechanism as mechanism
    from .isoComm_drivers import c, validate
else:
    import isoComm_mechanism as mechanism
    from isoComm_drivers import c, validate

MODES = ("ordered", "strict", "permissive")


class ProductPools:
    """Project donor RNA composition onto the frozen molecular role weights."""

    def __init__(self, study, mechanisms, human):
        self.model = mechanism.Study(study.parent, study, mechanisms, human)
        model = self.model
        summary = validate(mechanisms)["summary"]
        c.require(
            np.isclose(summary["concentration"], model.alpha), "Changed dispersion"
        )
        self.donors = pd.Index(model.v["donors"])
        self.weights = {
            name: mechanism.roleweights(model.t, mechanism.weights(model.t, name))
            for name in MODES
        }
        self.state_genes = {}
        self.role_scores = {}

    def counts_and_fractions(self, state, gene):
        key = state, gene
        if key not in self.state_genes:
            m = self.model
            observations = m.states == m.s.get_loc(state)
            ids = m.genes[gene]
            present = m.present[m.s.get_loc(state), :, m.g.get_loc(gene)]
            counts = np.zeros((len(self.donors), len(ids)))
            counts[m.donors[observations]] = m.x[observations][:, ids].toarray()
            depth = counts.sum(axis=1)
            c.require(
                np.array_equal(
                    depth, m.v["depth"][m.s.get_loc(state), :, m.g.get_loc(gene)]
                ),
                "Transcript denominator changed",
            )
            c.require(
                np.all(depth[present] > 0), "An observed donor has zero assigned reads"
            )
            fractions = np.divide(
                counts,
                depth[:, None],
                out=np.zeros_like(counts),
                where=depth[:, None] > 0,
            )
            fractions[~present] = np.nan
            prior = np.nanmean(fractions, axis=0)
            posterior = mechanism.posterior(depth[:, None], counts, m.alpha, prior)
            posterior[~present] = np.nan
            c.require(
                np.allclose(np.nansum(posterior, axis=1)[present], 1),
                "Posterior lost probability mass",
            )
            self.state_genes[key] = ids, counts, posterior
        return self.state_genes[key]

    def molecular_role(self, gene, partners, role):
        named = tuple(sorted(p for p in partners if (gene, p) in self.model.inc))
        return gene, named if role != "pathway" else (), role

    def score(self, state, identity, mode):
        key = state, identity, mode
        if key not in self.role_scores:
            gene, named, role = identity
            ids, counts, posterior = self.counts_and_fractions(state, gene)
            weights = self.weights[mode]
            w = weights[role].iloc[ids].to_numpy()
            if named:
                t = self.model.t.iloc[ids]
                interfaces = [
                    self.model.inc[gene, p].set_index("column").retention.loc[t.column]
                    for p in named
                ]
                w = weights["anchor"].iloc[ids].to_numpy() * np.min(interfaces, axis=0)
                if role == "receptor":
                    w *= t.transduction.to_numpy()
            # Include all isoforms in the denominator, including unproductive RNA.
            supported = np.any(posterior > 0, axis=0)
            self.role_scores[key] = (
                ids,
                counts,
                posterior,
                w,
                posterior[:, supported] @ w[supported],
            )
        return self.role_scores[key]


def compare_complex(young, aged):
    """Exact Shapley coefficients for geometrical complexes under donor swaps.

    Rows in young/aged are paired by the Cartesian product of independent donors.
    Multiplying each coefficient by its subunit score change allocates the whole
    complex change, including interactions among the mandatory subunits.
    """
    n = young.shape[1]
    coefficient = np.zeros_like(young)
    for size in range(n):
        for changed in combinations(range(n), size):
            before = young.copy()
            before[:, changed] = aged[:, changed]
            for j in set(range(n)) - set(changed):
                # The divided difference for a geometric mean has no finite
                # limit at zero. At tied scores the allocation is zero.
                after = before.copy()
                after[:, j] = aged[:, j]
                value = mechanism.geometric(after.T) - mechanism.geometric(before.T)
                difference = aged[:, j] - young[:, j]
                coefficient[:, j] += np.divide(
                    value, difference, out=np.zeros_like(value), where=difference != 0
                ) / (n * comb(n - 1, size))
    return coefficient


def attribution(pools, state, roles, young, aged):
    role_data = [pools.score(state, role, "ordered") for role in roles]
    ys, ag = np.repeat(young, len(aged)), np.tile(aged, len(young))
    lhs = np.column_stack([row[-1][ys] for row in role_data])
    rhs = np.column_stack([row[-1][ag] for row in role_data])
    coef = compare_complex(lhs, rhs)
    components = []
    for j, (role, (ids, counts, posterior, weights, _)) in enumerate(
        zip(roles, role_data)
    ):
        # A donor-matched contrast may inherit posterior mass from other
        # donors of the same state. Report those products with zero matched reads.
        observed = np.any(posterior[np.r_[young, aged]] > 0, axis=0)
        table = (
            pools.model.t.iloc[ids]
            .loc[
                observed,
                [
                    "gene",
                    "ensembl",
                    "transcript",
                    "protein_sha256",
                    "aa",
                    "nmd",
                    "topology",
                    "reference_location",
                    "ORF",
                ],
            ]
            .copy()
        )
        table["role"] = role[2]
        table["partner_specific_regions"] = ";".join(role[1])
        table["role_weight"] = weights[observed]
        for name, group in (("young", young), ("aged", aged)):
            n = counts[group][:, observed]
            table[f"reads_{name}"] = n.sum(axis=0).astype(int)
            table[f"donors_{name}"] = (n > 0).sum(axis=0)
            table[f"fraction_{name}"] = posterior[group][:, observed].mean(axis=0)
        d = posterior[ag][:, observed] - posterior[ys][:, observed]
        table["pool_contribution"] = (
            np.mean(coef[:, j, None] * d, axis=0) * weights[observed]
        )
        components.append(table)
    result = pd.concat(components, ignore_index=True)
    expectation = (mechanism.geometric(rhs.T) - mechanism.geometric(lhs.T)).mean()
    c.require(
        np.isclose(result.pool_contribution.sum(), expectation, atol=1e-10),
        "Transcript contributions do not reconstruct the complex",
    )
    return result


def read_edges(folder, focal_states, partner_states):
    frozen = validate(folder)
    pair = c.table(folder / "pooled_pairs.tsv")
    catalog = c.table(folder / "interactions.tsv")
    c.require(
        np.array_equal(pair.pair, np.arange(len(pair)))
        and np.array_equal(catalog.interaction, np.arange(len(catalog))),
        "Invalid catalog axes",
    )
    roster = pd.DataFrame(
        [
            (i, j)
            for a in focal_states
            for b in partner_states
            for i, j in ((a, b), (b, a))
        ],
        columns=["sender", "receiver"],
    )
    roster = roster.merge(pair, on=["sender", "receiver"], how="left", validate="1:1")
    roster["availability"] = np.select(
        [
            roster.pair.isna(),
            ~roster.assay.isin(["ISO-GE", "GE-ISO"]),
            roster.eligible.eq(0),
        ],
        [
            "pair unavailable in supplied run",
            "assay outside mixed contrast",
            "no eligible donor contrast",
        ],
        default="mixed contrast scored",
    )
    selected = roster.loc[
        roster.availability.eq("mixed contrast scored"), "pair"
    ].astype(int)
    with np.load(folder / "pooled_tests.npz") as z:
        use = np.isin(z["pair"], selected)
        frame = pd.DataFrame(
            {
                name: z[name][use]
                for name in (
                    "pair",
                    "interaction",
                    "n_case",
                    "n_reference",
                    "mean_case",
                    "mean_reference",
                    "delta",
                    "without_frequency",
                    "p",
                    "q",
                )
            }
        )
        c.require(
            np.allclose(c.adjust(z["p"]), z["q"], atol=1e-10), "Original edge FDR"
        )
    frame = frame.join(
        pair.set_index("pair")[["sender", "receiver", "assay"]], on="pair"
    )
    frame = frame.join(catalog.set_index("interaction"), on="interaction")
    c.require(
        len(frame)
        == roster.loc[roster.availability.eq("mixed contrast scored"), "eligible"].sum()
        and not frame.duplicated(["pair", "interaction"]).any(),
        "Interaction roster changed",
    )
    return frame, roster, frozen["tested"]


def partner_detection(expanded, hybrid, frame, observed, donor_ids, case):
    """Trace the short-read endpoint to the observed cell detections."""
    source = c.read(hybrid / "inputs.json")
    for name in ("expression.npz", "coverage.tsv", "crosswalk.tsv", "aliases.tsv"):
        checksums = [
            digest for path, digest in source.items() if Path(path).name == name
        ]
        c.require(
            checksums == [c.sha(expanded / name)], "Changed short-read input " + name
        )
    cov = c.table(expanded / "coverage.tsv")
    cov.columns = ["sample", "gate", "capture", "state", "cells"]
    crosswalk = c.table(expanded / "crosswalk.tsv").set_index("sample").donor
    c.require(
        crosswalk.index.is_unique and cov["sample"].isin(crosswalk.index).all(),
        "Unresolved short-read sample",
    )
    cov["donor"] = cov["sample"].map(crosswalk)
    gates = set(c.read(hybrid / "design.json")["capture_gates"])
    with np.load(expanded / "expression.npz") as z:
        genes = pd.Index(z["genes"])
        positives = z["positive"]
    c.require(
        genes.is_unique and positives.shape == (len(cov), len(genes)),
        "Short-read cell detection axes",
    )
    cov = cov[cov.gate.isin(gates)]
    groups = cov.groupby(["state", "donor"]).groups
    alias = c.table(expanded / "aliases.tsv").set_index("gene").symbol
    partner_side = np.where(frame.assay.eq("GE-ISO"), "ligand", "receptor")
    ensembl_checked = {}
    rows, assignments = [], []
    for edge in frame.itertuples():
        side = partner_side[edge.Index]
        partner_state = edge.sender if side == "ligand" else edge.receiver
        partner = getattr(edge, side)
        components = c.scoring.split_complex(partner)
        gene_index = genes.get_indexer([alias.get(gene, gene) for gene in components])
        c.require(
            (gene_index >= 0).all(), "A scored short-read subunit lacks a mapping"
        )
        young = tuple(donor_ids[observed[edge.Index] & ~case])
        aged = tuple(donor_ids[observed[edge.Index] & case])
        key = partner_state, partner, young, aged
        if key not in ensembl_checked:
            identifier = len(ensembl_checked)
            ensembl_checked[key] = identifier
            for group, ids in (("young", young), ("aged", aged)):
                detected = []
                for donor in ids:
                    index = np.array(list(groups[partner_state, donor]), dtype=int)
                    cells = int(cov.loc[index, "cells"].sum())
                    n = positives[np.ix_(index, gene_index)].sum(axis=0)
                    c.require(
                        ((0 <= n) & (n <= cells)).all(), "Short-read detection counts"
                    )
                    detected.append(n.min())
                    rows.extend(
                        {
                            "partner_profile": identifier,
                            "partner_state": partner_state,
                            "complex": partner,
                            "subunit": gene,
                            "donor": donor,
                            "group": group,
                            "captured_cells": cells,
                            "positive_cells": int(count),
                        }
                        for gene, count in zip(components, n)
                    )
        assignments.append(ensembl_checked[key])
    details = pd.DataFrame(rows)
    # For a complex the least-detected subunit is an upper bound, never an
    # observation of joint expression in a single stromal cell.
    limits = details.groupby(["partner_profile", "group", "donor"]).positive_cells.min()
    summary = (
        limits.groupby(["partner_profile", "group"])
        .agg(
            min_subunit_positive_cell_sum="sum",
            detected_donors=lambda x: int((x > 0).sum()),
        )
        .unstack()
    )
    summary.columns = [
        "short_read_" + group + "_" + measure for measure, group in summary
    ]
    summary = summary.loc[assignments].reset_index()
    return details, summary


def run(
    study,
    mechanisms,
    reference,
    hybrid,
    out,
    focal_states,
    partner_states,
    expanded=None,
):
    pools = ProductPools(study, mechanisms, reference)
    design = c.read(hybrid / "design.json")
    with np.load(hybrid / "pooled_scores.npz") as z:
        arrays = dict(z)
    axis = pd.Index(arrays["states"])
    c.require(set(focal_states + partner_states).issubset(axis), "Unknown state")
    c.require(
        not set(focal_states) & set(partner_states),
        "Sender and partner sets must be disjoint",
    )
    c.require(not design["by_gate"], "Select a pooled mixed-assay run")
    frame, roster, edge_family = read_edges(hybrid, focal_states, partner_states)
    c.require(len(frame) > 0, "No mixed edges for these states")
    sender = axis.get_indexer(frame.sender)
    receiver = axis.get_indexer(frame.receiver)
    lhs = arrays["ligand"][frame.interaction, sender]
    rhs = arrays["receptor"][frame.interaction, receiver]
    product = lhs * rhs
    observed = np.isfinite(product)
    case = arrays["case"]
    c.require(
        np.array_equal(observed[:, case].sum(1), frame.n_case)
        and np.array_equal(observed[:, ~case].sum(1), frame.n_reference)
        and np.allclose(c.signed_effect(product, case), frame.delta),
        "Frozen edge scores",
    )
    focal_sender = frame.assay.eq("ISO-GE").to_numpy()
    c.require(
        np.all(
            np.where(
                focal_sender,
                frame.sender.isin(focal_states),
                frame.receiver.isin(focal_states),
            )
        ),
        "Requested focal state must be the KINNEX endpoint",
    )
    donor_ids = pools.donors.get_indexer(arrays["donors"])
    pooled_freq = arrays["frequency"][sender] * arrays["frequency"][receiver]

    profile_by_key = {}
    summaries, details, profile_tests, assignments = [], [], [], []
    for row in frame.itertuples():
        i = row.Index
        is_sender = focal_sender[i]
        state = row.sender if is_sender else row.receiver
        actual = lhs[i] if is_sender else rhs[i]
        partner = rhs[i] if is_sender else lhs[i]
        c.require((donor_ids[observed[i]] >= 0).all(), "Missing KINNEX donor")
        young = donor_ids[observed[i] & ~case]
        aged = donor_ids[observed[i] & case]
        own = c.scoring.split_complex(row.ligand if is_sender else row.receptor)
        counterpart = c.scoring.split_complex(row.receptor if is_sender else row.ligand)
        kind = (
            (
                "pathway"
                if row.interaction_class == "Non-protein Signaling"
                else "binding"
            )
            if is_sender
            else "receptor"
        )
        roles = tuple(pools.molecular_role(g, counterpart, kind) for g in own)
        key = state, roles, tuple(young), tuple(aged)
        if key not in profile_by_key:
            index = len(summaries)
            profile_by_key[key] = index
            full = {}
            for mode in MODES:
                full[mode] = mechanism.geometric(
                    np.stack([pools.score(state, role, mode)[-1] for role in roles])
                )
            a, b = full["ordered"][young], full["ordered"][aged]
            c.require(
                np.allclose(a, actual[observed[i] & ~case])
                and np.allclose(b, actual[observed[i] & case]),
                "Frozen focal role changed",
            )
            profiles = attribution(pools, state, roles, young, aged)
            profiles["profile"] = index
            profiles["state"] = state
            details.append(profiles)
            value = {
                "profile": index,
                "direction": "outgoing" if is_sender else "incoming",
                "focal_state": state,
                "focal_complex": "+".join(own),
                "molecular_role": kind,
                "young_donors": ";".join(pools.donors[young]),
                "aged_donors": ";".join(pools.donors[aged]),
                "young": a.mean(),
                "aged": b.mean(),
                "delta": b.mean() - a.mean(),
                "matched_donors": len(young) + len(aged),
                "named_interaction_region": any(role[1] for role in roles),
            }
            for mode in MODES[1:]:
                value[mode + "_delta"] = (
                    full[mode][aged].mean() - full[mode][young].mean()
                )
            summaries.append(value)
            ordered = full["ordered"].copy()
            ordered[~np.isin(np.arange(len(ordered)), np.r_[young, aged])] = np.nan
            profile_tests.append(ordered)
        index = profile_by_key[key]
        summary = summaries[index]
        c.require(
            np.isclose(summary["young"], actual[observed[i] & ~case].mean())
            and np.isclose(summary["aged"], actual[observed[i] & case].mean()),
            "Reused focal role disagrees with frozen scores",
        )
        fixed = (
            partner[observed[i] & case].mean() + partner[observed[i] & ~case].mean()
        ) / 2
        unweighted = partner / pooled_freq[i]
        fixed_unweighted = (
            unweighted[observed[i] & case].mean()
            + unweighted[observed[i] & ~case].mean()
        ) / 2
        assignments.append((index, fixed, fixed_unweighted))

    profiles = pd.DataFrame(summaries).rename(
        columns={
            "delta": "functional_pool_delta",
            "young": "functional_pool_young",
            "aged": "functional_pool_aged",
        }
    )
    statistics = c.tests(np.stack(profile_tests), pools.model.case)
    c.require(
        np.allclose(profiles.functional_pool_delta, statistics.delta),
        "Profile statistics",
    )
    profiles["pool_p"] = statistics.p
    profiles["pool_q"] = c.adjust(statistics.p)
    profiles["pool_leave_one_min"] = statistics.omit_min
    profiles["pool_leave_one_max"] = statistics.omit_max
    profiles["pool_direction_stable"] = statistics.stable
    profiles["direction_across_coding_priors"] = (
        profiles.functional_pool_delta * profiles.strict_delta > 0
    ) & (profiles.functional_pool_delta * profiles.permissive_delta > 0)
    assignments = pd.DataFrame(
        assignments, columns=["profile", "fixed_partner", "fixed_partner_unweighted"]
    )
    frame = pd.concat([frame, assignments], axis=1).join(
        profiles.set_index("profile"), on="profile"
    )
    if expanded is not None:
        detection, by_edge = partner_detection(
            expanded, hybrid, frame, observed, arrays["donors"], case
        )
        frame = pd.concat([frame, by_edge], axis=1)
    frame["splice_delta"] = frame.functional_pool_delta * frame.fixed_partner
    frame["splice_delta_unweighted"] = (
        frame.functional_pool_delta * frame.fixed_partner_unweighted
    )
    frame["same_direction_as_total"] = (frame.splice_delta * frame.delta > 0) & (
        frame.splice_delta * frame.without_frequency > 0
    )
    evidence = c.table(mechanisms / "roles.tsv")[
        [
            "interaction",
            "location",
            "partner_regions",
            "localization_evidence",
            "signal_evidence",
        ]
    ]
    frame = frame.merge(evidence, on="interaction", validate="m:1")
    frame["molecular_status"] = "predicted from RNA and protein annotation"
    frame["protein_status"] = "no matched protein measurement supplied"
    frame["pool_magnitude"] = abs(frame.functional_pool_delta)
    frame["splice_magnitude"] = abs(frame.splice_delta)
    frame.sort_values(
        [
            "focal_state",
            "direction",
            "pool_magnitude",
            "splice_magnitude",
            "interaction",
            "pair",
        ],
        ascending=[True, True, False, False, True, True],
        inplace=True,
    )
    frame["rank"] = frame.groupby(["focal_state", "direction"]).cumcount() + 1

    out.mkdir(parents=True, exist_ok=False)
    c.write(
        frame.drop(columns=["pool_magnitude", "splice_magnitude"]),
        out / "ranked_edges.tsv.gz",
    )
    c.write(profiles, out / "functional_profiles.tsv")
    values = (
        pd.DataFrame(
            np.stack(profile_tests), columns=pd.Index(pools.donors, name="donor")
        )
        .rename_axis("profile")
        .stack()
        .rename("functional_score")
        .reset_index()
    )
    values["cohort"] = values.donor.map(c.read(study)["groups"])
    c.write(values, out / "profile_donor_scores.tsv.gz")
    c.write(
        pd.concat(details, ignore_index=True), out / "transcript_contributions.tsv.gz"
    )
    c.write(roster, out / "pair_coverage.tsv")
    if expanded is not None:
        c.write(detection, out / "short_read_partner_detection.tsv.gz")
    c.save(
        out / "method.json",
        {
            "edges": len(frame),
            "focal_profiles": len(profiles),
            "original_edge_family": edge_family,
            "contrast": c.read(study)["contrast"],
            "pool_bh_family": "distinct tested state, subunit, partner-region, role and matched-donor profiles in requested scope",
            "role_weighting": "frozen ordered priors, with strict and permissive prior sensitivity",
            "ranking": "absolute focal functional pool change within state and direction, then absolute fixed-partner splice impact",
            "protein_measurements": "none supplied",
            "source_scores_sha256": c.sha(hybrid / "pooled_scores.npz"),
            "source_transcripts_sha256": c.sha(
                study.parent / "inventory" / "transcript_fractions.tsv.gz"
            ),
        },
    )
    print(f"{len(frame):,} edges, {len(profiles):,} distinct focal tests")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("study", "mechanisms", "reference", "hybrid", "output"):
        p.add_argument(key, type=Path)
    p.add_argument("--focal-state", required=True, action="append")
    p.add_argument("--partner-state", required=True, action="append")
    p.add_argument(
        "--expanded", type=Path, help="Verified source for short-read cell detections"
    )
    a = p.parse_args()
    run(
        a.study,
        a.mechanisms,
        a.reference,
        a.hybrid,
        a.output,
        sorted(set(a.focal_state)),
        sorted(set(a.partner_state)),
        a.expanded,
    )


if __name__ == "__main__":
    main()
