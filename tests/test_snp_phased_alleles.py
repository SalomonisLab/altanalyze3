"""snp.phased_alleles writes the reads and alleles that allelic_tests.HaplotypeIndex counts for one site and gene."""
import csv
import gzip
import os

import pandas as pd
import pytest

from altanalyze3.components.snp import allelic_tests, phased_alleles

SITE = "chr1:1000:A:G"
GENE = "ENSG1"


def _gz(path, header, rows):
    with gzip.open(path, "wt") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")


@pytest.fixture
def world(tmp_path):
    ph = tmp_path / "phase" / "chr1"
    ph.mkdir(parents=True)
    sh = ["donor", "site_id", "block", "phase_bit", "block_sites"]
    rh = ["molecule_id", "uid", "cb_rc", "block", "haplotype", "votes_agree", "votes_disagree", "index_rows"]
    # D1: site in a 3-site block, REF on haplotype 1
    _gz(ph / "D1.sites.tsv.gz", sh, [("D1", SITE, "chr1:900:C:T", 1, 3), ("D1", "chr1:900:C:T", "chr1:900:C:T", 0, 3)])
    _gz(ph / "D1.reads.tsv.gz", rh, [
        ("1.L1", "L1", "AC", "chr1:900:C:T", 1, 2, 0, GENE + "|HSC|ENST1"),          # REF
        ("2.L1", "L1", "AC", "chr1:900:C:T", 0, 2, 0, GENE + "|HSC|ENST1"),          # ALT
        ("3.L1", "L1", "AC", "chr1:900:C:T", -1, 1, 1, GENE + "|HSC|ENST1"),         # ambiguous
        ("4.L1", "L1", "AC", "chr1:900:C:T", 1, 1, 0, ""),                           # unindexed
        ("5.L1", "L1", "AC", "chr1:900:C:T", 0, 1, 0, "ENSG2|HSC|ENST9"),            # other gene
        ("6.L2", "L2", "GT", "chr1:900:C:T", 0, 3, 0, "ENSG2|MPP|;" + GENE + "|MPP|"),  # ALT, two genes
        ("7.L1", "L1", "AC", "chr1:5000:G:A", 1, 1, 0, GENE + "|HSC|ENST1"),         # another block
    ])
    # D2: site alone in its block -> not phased
    _gz(ph / "D2.sites.tsv.gz", sh, [("D2", SITE, SITE, 0, 1)])
    _gz(ph / "D2.reads.tsv.gz", rh, [("8.L3", "L3", "AC", SITE, 0, 1, 0, GENE + "|HSC|ENST1")])
    # D3: homozygous, never read
    geno = tmp_path / "geno.tsv.gz"
    _gz(geno, ["site_id", "donor", "genotype", "tier"],
        [(SITE, "D1", "0/1", "high"), (SITE, "D2", "0/1", "high"), (SITE, "D3", "1/1", "high"),
         (SITE, "D4", "0/1", "low"), ("chr1:900:C:T", "D1", "0/1", "high")])
    return dict(phase=str(tmp_path / "phase"), geno=str(geno), out=str(tmp_path / "out"))


def _rows(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_reads_and_alleles(world):
    assert phased_alleles.main(["--site", SITE, "--gene", GENE, "--phase_dir", world["phase"], "--genotypes",
                                world["geno"], "--tiers", "high", "--variant_id", "V1", "--out", world["out"]]) == 0
    rows = _rows(os.path.join(world["out"], "phased_alleles.tsv"))
    assert {r["molecule_id"]: r["phased_allele"] for r in rows} == {"1.L1": "REF", "2.L1": "ALT", "6.L2": "ALT"}
    assert {r["variant_id"] for r in rows} == {"V1"}
    d = {r["donor"]: r for r in _rows(os.path.join(world["out"], "phased_alleles_by_donor.tsv"))}
    assert set(d) == {"D1", "D2"}                       # D3 homozygous, D4 low tier: not selected
    assert d["D2"]["status"] == "single_site_block"
    assert (d["D1"]["REF"], d["D1"]["ALT"], d["D1"]["reads_in_block"], d["D1"]["reads_ambiguous_haplotype"],
            d["D1"]["reads_unindexed"], d["D1"]["reads_other_gene"]) == ("1", "2", "6", "1", "1", "1")


def test_equals_haplotype_index(world):
    lib = pd.DataFrame(dict(uid=["L1", "L2", "L3"], donor=["D1", "D1", "D2"], unit=["D1|x", "D1|x", "D2|x"],
                            covariate=["x", "x", "x"]))
    het = {"D1": {SITE}, "D2": {SITE}}
    idx = allelic_tests.HaplotypeIndex(world["phase"], "chr1", lib, het, {SITE: (GENE,)})
    rec = idx.records([SITE])
    want = {m: ("REF" if a == 1 else "ALT") for m, a in zip(rec.molecule_id, rec.A)}
    phased_alleles.main(["--site", SITE, "--gene", GENE, "--phase_dir", world["phase"], "--genotypes", world["geno"],
                         "--tiers", "high", "--out", world["out"]])
    got = {r["molecule_id"]: r["phased_allele"] for r in _rows(os.path.join(world["out"], "phased_alleles.tsv"))}
    assert got == want and len(got) == 3


def test_missing_phase_files_stop(world):
    os.remove(os.path.join(world["phase"], "chr1", "D2.sites.tsv.gz"))
    with pytest.raises(SystemExit, match="phase sites missing"):
        phased_alleles.main(["--site", SITE, "--gene", GENE, "--phase_dir", world["phase"], "--genotypes",
                             world["geno"], "--tiers", "high", "--out", world["out"]])
