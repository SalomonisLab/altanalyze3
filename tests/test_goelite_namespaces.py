"""GO-Elite --namespaces (user request 2026-12-02): test only the terms of the chosen GO namespaces.
The denominator stays every annotated gene; the default (no flag) output is unchanged."""
import pandas as pd
import pytest

from altanalyze3.components.goelite import main as goelite_main
from altanalyze3.components.goelite.runner import _bh_fdr

OBO = """format-version: 1.2

[Term]
id: GO:0000001
name: process one
namespace: biological_process

[Term]
id: GO:0000002
name: process two
namespace: biological_process

[Term]
id: GO:0000003
name: function one
namespace: molecular_function

[Term]
id: GO:0000004
name: component one
namespace: cellular_component
"""

ASPECT = {"GO:0000001": "P", "GO:0000002": "P", "GO:0000003": "F", "GO:0000004": "C"}
MEMBERS = {"GO:0000001": range(0, 10), "GO:0000002": range(10, 20), "GO:0000003": range(0, 8), "GO:0000004": range(20, 60)}


def _write(tmp_path):
    obo = tmp_path / "go.obo"; obo.write_text(OBO)
    lines = []
    for go, idx in MEMBERS.items():
        for i in idx:
            g = f"G{i}"
            lines.append("\t".join(["UniProtKB", "P" + g, g, "involved_in", go, "PMID:1", "IDA", "", ASPECT[go],
                                    g + " name", "", "protein", "taxon:9606", "20240101", "UniProt", "", ""]))
    gaf = tmp_path / "goa.gaf"; gaf.write_text("!gaf-version: 2.2\n" + "\n".join(lines) + "\n")
    q = tmp_path / "q.txt"; q.write_text("\n".join(f"G{i}" for i in list(range(0, 8)) + [12, 13]) + "\n")
    return obo, gaf, q


def _run(tmp_path, name, extra=()):
    obo, gaf, q = _write(tmp_path)
    out = tmp_path / name
    rc = goelite_main.main(["--obo", str(obo), "--gaf", str(gaf), "--query", str(q), "--outdir", str(out),
                            "--name", name, "--min-term-size", "2", *extra])
    assert rc == 0
    return pd.read_csv(out / f"{name}_goelite_results.tsv", sep="\t")


def test_default_tests_every_namespace(tmp_path):
    df = _run(tmp_path, "all")
    assert set(df.term_id) == {"GO:0000001", "GO:0000002", "GO:0000003"}  # GO:0000004 has no query gene


def test_bp_restriction_keeps_p_and_denominator_and_recomputes_fdr_over_bp_only(tmp_path):
    full = _run(tmp_path, "all").set_index("term_id")
    for flag in ("BP", "biological_process", " bp "):
        bp = _run(tmp_path, "bp", ("--namespaces", flag)).set_index("term_id")
        assert set(bp.index) == {"GO:0000001", "GO:0000002"}
        assert (bp.background_total == 60).all() and (full.background_total == 60).all()  # all annotated genes
        for col in ("p_value", "z_score", "overlap", "term_total"):
            assert bp[col].tolist() == full.loc[bp.index, col].tolist()
        assert bp.fdr.tolist() == pytest.approx(list(_bh_fdr(bp.p_value.tolist())))


def test_two_namespaces_and_bad_input(tmp_path):
    two = _run(tmp_path, "two", ("--namespaces", "BP,MF"))
    assert set(two.term_id) == {"GO:0000001", "GO:0000002", "GO:0000003"}
    with pytest.raises(SystemExit):
        _run(tmp_path, "bad", ("--namespaces", "biological_proces"))
    obo, gaf, q = _write(tmp_path)
    mapp = tmp_path / "m.txt"; mapp.write_text("UID\tSystemCode\tMAPP\nG1\tEn\tP:WP1\nG2\tEn\tP:WP1\n")
    with pytest.raises(SystemExit):
        goelite_main.main(["--gene-sets", str(mapp), "--query", str(q), "--outdir", str(tmp_path / "gs"),
                           "--namespaces", "BP"])
