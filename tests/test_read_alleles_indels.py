"""read_alleles on simple indels: the per-read class equals snp.read_sites.classify_indel (the allelic tests'
rule), the SNV path is unchanged, and malformed alleles are refused."""
import csv
import os

import pysam
import pytest

from altanalyze3.components.bam import read_alleles as ra
from altanalyze3.components.snp import read_sites

SEQ = ("ACGTTGCAAGCTTGACCGTAGGCTAACGTTAGCCATGGCATTCAGGTACCGATTGCAAGTCCAGTTAGCAACG" * 4)[:300]


def _read(name, start0, cigar, seq, flag=0):
    a = pysam.AlignedSegment()
    a.query_name = name
    a.flag = flag
    a.reference_id = 0
    a.reference_start = start0
    a.mapping_quality = 60
    a.cigarstring = cigar
    a.query_sequence = seq
    a.set_tag("CB", "AAAACCCCGGGGTTTT")
    return a


@pytest.fixture
def world(tmp_path):
    tmp = str(tmp_path)
    fa = os.path.join(tmp, "g.fa")
    with open(fa, "w") as fh:
        fh.write(">chr7\n" + SEQ + "\n")
    pysam.faidx(fa)
    snv = 50
    alt_base = "T" if SEQ[snv - 1] != "T" else "G"
    s2 = SEQ[:snv - 1] + alt_base + SEQ[snv:]
    dpos, dlen = 120, 2          # DEL: anchor 120, deletes 121-122
    ipos, iseq = 200, "GG"       # INS of GG after anchor 200
    reads = [
        _read("molecule/1", 30, "120M", SEQ[30:150]),                                       # REF SNV, REF DEL
        _read("molecule/2", 30, "{}M{}D{}M".format(dpos - 30, dlen, 150 - dpos - dlen),
              s2[30:dpos] + s2[dpos + dlen:150]),                                           # ALT SNV, ALT DEL
        _read("molecule/3", 20, "20M30N40M", SEQ[20:40] + SEQ[70:110]),                     # splices over SNV
        _read("molecule/4", 180, "20M2I30M", SEQ[180:200] + iseq + SEQ[200:230]),           # ALT INS
        _read("molecule/5", 180, "50M", SEQ[180:230]),                                      # REF INS
        _read("molecule/7", 100, "{}M1D{}M".format(dpos - 100, 140 - dpos - 1),
              SEQ[100:dpos] + SEQ[dpos + 1:140]),                                           # 1-bp DEL: OTHER
        _read("molecule/8", 100, "{}M40N30M".format(dpos - 100 + 1), SEQ[100:dpos + 1] + SEQ[dpos + 41:dpos + 71]),
        _read("molecule/9", 205, "40M", SEQ[205:245]),                                      # starts after INS
    ]
    bam = os.path.join(tmp, "x.bam")
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr7", "LN": len(SEQ)}]}
    with pysam.AlignmentFile(bam + ".u.bam", "wb", header=hdr) as out:
        for r in reads:
            out.write(r)
    pysam.sort("-o", bam, bam + ".u.bam")
    pysam.index(bam)
    samples = os.path.join(tmp, "samples.tsv")
    with open(samples, "w") as fh:
        fh.write("uid\tbam\nS1\t{}\n".format(bam))
    variants = dict(
        snv="rsS:chr7:{}:{}:{}".format(snv, SEQ[snv - 1], alt_base),
        dele="rsD:chr7:{}:{}:{}".format(dpos, SEQ[dpos - 1:dpos + dlen], SEQ[dpos - 1]),
        ins="rsI:chr7:{}:{}:{}".format(ipos, SEQ[ipos - 1], SEQ[ipos - 1] + iseq))
    return dict(tmp=tmp, fa=fa, bam=bam, samples=samples, variants=variants, reads=reads)


def _run(world, keys, out="out"):
    o = os.path.join(world["tmp"], out)
    argv = ["--samples", world["samples"], "--fasta", world["fa"], "--out", o, "--region", "chr7:1-300"]
    for k in keys:
        argv += ["--variant", world["variants"][k]]
    assert ra.main(argv) == 0
    with open(os.path.join(o, "read_alleles.tsv")) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return o, rows


def test_parse_variant_types_and_refusals():
    assert ra.parse_variant("a:chr1:10:A:G")["vtype"] == "SNV"
    assert ra.parse_variant("a:chr1:10:T:TC")["vtype"] == "INS"
    assert ra.parse_variant("a:chr1:10:TCA:T")["vtype"] == "DEL"
    for bad in ("a:chr1:10:A:A", "a:chr1:10:AT:GC", "a:chr1:10:TC:AC", "a:chr1:10:N:A", "a:chr1:10:A:"):
        with pytest.raises(ValueError):
            ra.parse_variant(bad)


def test_indel_classes_equal_read_sites_rule(world):
    _, rows = _run(world, ["dele", "ins"])
    got = {(r["variant_id"], r["molecule_id"]): r["allele_class"] for r in rows}
    assert got[("rsD", "1.S1")] == "REF"
    assert got[("rsD", "2.S1")] == "ALT"
    assert got[("rsD", "7.S1")] == "OTHER"
    assert got[("rsI", "4.S1")] == "ALT"
    assert got[("rsI", "5.S1")] == "REF"
    assert got[("rsI", "9.S1")] == "NOT_SPANNED"
    # every call equals classify_indel on the same read, the rule the allelic tests count with
    v = {k: ra.parse_variant(world["variants"][k]) for k in ("dele", "ins")}
    with pysam.AlignmentFile(world["bam"]) as bam:
        for read in bam.fetch("chr7"):
            for k, vv in v.items():
                key = (vv["id"], ra.molecule_id(read.query_name, "S1"))
                if read.reference_start <= vv["pos"] - 1 < read.reference_end:
                    assert got[key] == read_sites.classify_indel(read, vv, 5), key
                else:
                    assert got[key] == "NOT_SPANNED", key
    bases = {(r["variant_id"], r["allele_class"]): r["base"] for r in rows if r["allele_class"] in ("REF", "ALT")}
    assert bases[("rsD", "REF")] == v["dele"]["ref"] and bases[("rsD", "ALT")] == v["dele"]["alt"]
    assert bases[("rsI", "ALT")] == v["ins"]["alt"]


def test_indel_window_is_a_parameter(world):
    v = ra.parse_variant(world["variants"]["dele"])
    shifted = dict(v, pos=v["pos"] + 8)
    with pysam.AlignmentFile(world["bam"]) as bam:
        r2 = [r for r in bam.fetch("chr7") if r.query_name == "molecule/2"][0]
    assert ra.classify(r2, shifted, 5)[1] != "ALT"
    assert ra.classify(r2, shifted, 10)[1] == "ALT"


def test_snv_rows_are_unchanged_by_indel_support(world):
    _, alone = _run(world, ["snv"], out="snv_only")
    _, mixed = _run(world, ["snv", "dele", "ins"], out="mixed")
    snv_mixed = [r for r in mixed if r["variant_id"] == "rsS"]
    assert alone == snv_mixed
    cls = {r["molecule_id"]: r["allele_class"] for r in alone}
    assert cls["1.S1"] == "REF" and cls["2.S1"] == "ALT" and cls["3.S1"] == "SPLICE"


def test_fasta_check_covers_every_ref_base(world):
    v = world["variants"]["dele"].split(":")
    bad = ":".join(v[:3] + [v[3][0] + ("A" if v[3][1] != "A" else "C") + v[3][2:], v[4]])
    with pytest.raises(ValueError, match="FASTA"):
        ra.main(["--samples", world["samples"], "--fasta", world["fa"], "--out", os.path.join(world["tmp"], "bad"),
                 "--variant", bad])
