#!/usr/bin/env python3
"""Phased allele of every read of one gene at one heterozygous site, for the ISV allele column.

A haplotype test of ``allelic_tests`` counts a read for a site when read-backed phasing puts the read in the
phase block of the site, whether or not the read covers the site. This module writes those reads with the
allele they carry, so ``isv_web_remote --variant_phased`` can mark the reads the test counted.

The rule is ``allelic_tests.HaplotypeIndex``, applied to one site and one gene:
  * donors: heterozygous (0/1) at the site in ``--genotypes``, selected with ``allelic_tests.select_het`` for
    ``--tiers`` and ``--tier_scope`` (the selection of the test run);
  * the site must sit in a phase block of more than one site in ``<phase_dir>/<chrom>/<donor>.sites.tsv.gz``;
  * reads of ``<phase_dir>/<chrom>/<donor>.reads.tsv.gz`` in that block, with a haplotype (not -1), and an
    index row for ``--gene``;
  * allele: REF when the read's haplotype equals the site's phase bit, ALT otherwise.

Run:
  python -m altanalyze3.components.snp.phased_alleles --site chr12:11825015:T:C --gene ENSG00000139083 \\
      --phase_dir <root>/phase_tier_high --genotypes <root>/stats/chr12/donor_site_genotypes.tsv.gz \\
      --tiers high --tier_scope donor --variant_id ETV6_chr12_11825015_T_C --out <outdir>

Outputs in --out:
  phased_alleles.tsv              one row per read: variant_id, site_id, molecule_id, uid, donor, block,
                                  haplotype, phase_bit, phased_allele (REF or ALT)
  phased_alleles_by_donor.tsv     one row per heterozygous donor: block, block_sites, phase_bit, REF and ALT
                                  reads, reads set aside and why
  logs/phased_alleles.parameters.json
"""
import argparse
import csv
import datetime
import gzip
import hashlib
import json
import os
import sys
from collections import Counter

import pandas as pd

try:
    from altanalyze3.components.snp.allelic_tests import select_het
except ImportError:  # run as a plain script beside allelic_tests.py
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from allelic_tests import select_het

READ_FIELDS = ["variant_id", "site_id", "molecule_id", "uid", "donor", "block", "haplotype", "phase_bit",
               "phased_allele"]
DONOR_FIELDS = ["variant_id", "site_id", "donor", "tier", "block", "block_sites", "phase_bit", "REF", "ALT",
                "reads_in_block", "reads_ambiguous_haplotype", "reads_unindexed", "reads_other_gene", "status"]


def het_donors(genotypes, site, tiers, scope):
    """{donor: tier} of the heterozygous donors at `site` selected as the test run selects them."""
    parts = []
    for ch in pd.read_csv(genotypes, sep="\t", dtype={"site_id": str, "tier": str, "genotype": str, "donor": str},
                          chunksize=2_000_000):
        parts.append(ch[ch.site_id == site])
    dg = pd.concat(parts, ignore_index=True)
    if dg.empty:
        raise SystemExit("site {} has no row in {}".format(site, genotypes))
    sel = select_het(dg, tiers, scope, None, {site})
    return dict(zip(sel.donor, sel.tier)), dict(Counter(dg.genotype))


def phase_site(phase_dir, chrom, donor, site):
    """(block, phase_bit, block_sites) of `site` in the donor's phase, or None when the donor's phase lacks it."""
    p = os.path.join(phase_dir, chrom, "{}.sites.tsv.gz".format(donor))
    if not os.path.exists(p):
        raise SystemExit("phase sites missing for donor {}: {}".format(donor, p))
    with gzip.open(p, "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["site_id"] == site:
                return r["block"], int(r["phase_bit"]), int(r["block_sites"])
    return None


def phased_reads(phase_dir, chrom, donor, block, bit, gene, counts):
    """Reads of `gene` phased into `block`, with their allele at the site (HaplotypeIndex rule)."""
    p = os.path.join(phase_dir, chrom, "{}.reads.tsv.gz".format(donor))
    if not os.path.exists(p):
        raise SystemExit("phase reads missing for donor {}: {}".format(donor, p))
    out = []
    with gzip.open(p, "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["block"] != block:
                continue
            counts["reads_in_block"] += 1
            if r["haplotype"] == "-1":
                counts["reads_ambiguous_haplotype"] += 1
                continue
            if not r["index_rows"]:
                counts["reads_unindexed"] += 1
                continue
            if not any(x.split("|")[0] == gene for x in r["index_rows"].split(";")):
                counts["reads_other_gene"] += 1
                continue
            h = int(r["haplotype"])
            allele = "REF" if h == bit else "ALT"
            counts[allele] += 1
            out.append(dict(molecule_id=r["molecule_id"], uid=r["uid"], donor=donor, block=block, haplotype=h,
                            phase_bit=bit, phased_allele=allele))
    return out


def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        h.update(fh.read())
    return h.hexdigest()


def build_arg_parser():
    ap = argparse.ArgumentParser(prog="python -m altanalyze3.components.snp.phased_alleles",
                                 description="Phased allele of every read of one gene at one heterozygous site.")
    ap.add_argument("--site", required=True, help="site id CHROM:POS:REF:ALT as in the phase and genotype tables")
    ap.add_argument("--gene", required=True, help="Ensembl gene id; reads need an index row for it")
    ap.add_argument("--phase_dir", required=True, help="phase_haplotypes output of the test run (<chrom>/<donor>.*)")
    ap.add_argument("--genotypes", required=True, help="allelic_tests donor_site_genotypes.tsv.gz of the chromosome")
    ap.add_argument("--tiers", default=None, help="comma list of tiers of the test run (default: all)")
    ap.add_argument("--tier_scope", default="donor", choices=("donor", "site"))
    ap.add_argument("--variant_id", default=None, help="id written in the variant_id column (default: the site id)")
    ap.add_argument("--out", required=True)
    return ap


def main(argv=None):
    a = build_arg_parser().parse_args(argv)
    started = datetime.datetime.now().isoformat(timespec="seconds")
    site, chrom = a.site, a.site.split(":")[0]
    vid = a.variant_id or site
    tiers = a.tiers.split(",") if a.tiers else None
    donors, genotype_counts = het_donors(a.genotypes, site, tiers, a.tier_scope)
    print("[phased_alleles] {} {}: {} heterozygous donors selected (tiers {}, scope {}); genotypes {}".format(
        vid, site, len(donors), a.tiers or "all", a.tier_scope, genotype_counts), flush=True)
    os.makedirs(os.path.join(a.out, "logs"), exist_ok=True)
    rows, drows = [], []
    for d in sorted(donors):
        c = Counter()
        ps = phase_site(a.phase_dir, chrom, d, site)
        base = dict(variant_id=vid, site_id=site, donor=d, tier=donors[d])
        if ps is None:
            drows.append(dict(base, block="", block_sites=0, phase_bit="", status="site_not_in_donor_phase"))
            continue
        block, bit, nsites = ps
        if nsites <= 1:
            drows.append(dict(base, block=block, block_sites=nsites, phase_bit=bit, status="single_site_block"))
            continue
        rr = phased_reads(a.phase_dir, chrom, d, block, bit, a.gene, c)
        for r in rr:
            r.update(variant_id=vid, site_id=site)
        rows.extend(rr)
        drows.append(dict(base, block=block, block_sites=nsites, phase_bit=bit, status="phased", **c))
    ids = Counter(r["molecule_id"] for r in rows)
    dup = sorted(k for k, n in ids.items() if n > 1)
    if dup:
        raise AssertionError("{} molecules phased twice, e.g. {}".format(len(dup), dup[:5]))
    for d in drows:
        for k in DONOR_FIELDS:
            d.setdefault(k, 0)
        if d["status"] == "phased" and d["REF"] + d["ALT"] + d["reads_ambiguous_haplotype"] + d["reads_unindexed"] \
                + d["reads_other_gene"] != d["reads_in_block"]:
            raise AssertionError("read classes do not partition the block reads of donor {}".format(d["donor"]))
    rp = os.path.join(a.out, "phased_alleles.tsv")
    dp = os.path.join(a.out, "phased_alleles_by_donor.tsv")
    with open(rp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=READ_FIELDS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    with open(dp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=DONOR_FIELDS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(drows)
    tot = Counter(r["phased_allele"] for r in rows)
    st = Counter(d["status"] for d in drows)
    print("[phased_alleles] {}: {} reads phased (REF {}, ALT {}); donors {}".format(
        vid, len(rows), tot.get("REF", 0), tot.get("ALT", 0), dict(st)), flush=True)
    params = dict(module="altanalyze3.components.snp.phased_alleles", argv=sys.argv if argv is None else list(argv),
                  started=started, finished=datetime.datetime.now().isoformat(timespec="seconds"),
                  site=site, gene=a.gene, variant_id=vid, phase_dir=a.phase_dir, genotypes=a.genotypes,
                  tiers=a.tiers, tier_scope=a.tier_scope, donors_selected=len(donors), donor_status=dict(st),
                  genotype_counts=genotype_counts, module_sha256=_sha256(os.path.abspath(__file__)),
                  pandas=pd.__version__, python=sys.version.split()[0],
                  outputs=dict(phased_alleles=rp, read_rows=len(rows), REF=tot.get("REF", 0), ALT=tot.get("ALT", 0),
                               by_donor=dp, donor_rows=len(drows)))
    with open(os.path.join(a.out, "logs", "phased_alleles.parameters.json"), "w") as fh:
        json.dump(params, fh, indent=2)
    print("[phased_alleles] wrote {} read rows -> {}".format(len(rows), rp), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
