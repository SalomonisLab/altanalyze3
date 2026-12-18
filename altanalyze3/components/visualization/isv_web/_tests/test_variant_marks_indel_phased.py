"""Allele marks for indels, phased alleles (--variant_phased) and the mark width on a short exon."""
from unittest.mock import patch

from matplotlib.patches import Rectangle

from altanalyze3.components.visualization.isv_web import isv_web_remote as remote

HEADER = ("variant_id\tchrom\tpos\tref\talt\tuid\tmolecule_id\tread_name\tcb_bam\tcb_rc\tflag\tsecondary\t"
          "supplementary\tmapq\tbase\tallele_class\tcigar_op\n")


def _table(tmp_path, rows, ref="A", alt="G", pos=150):
    p = tmp_path / "read_alleles.tsv"
    lines = []
    for mid, cls in rows:
        base = {"REF": ref, "ALT": alt}.get(cls, "T" if cls == "OTHER" and len(ref) == 1 else "")
        lines.append("rsX\tchr1\t{}\t{}\t{}\tS1\t{}\tmolecule/{}\tAC\tGT\t0\t0\t0\t60\t{}\t{}\t\n".format(
            pos, ref, alt, mid, mid.split(".")[0], base, cls))
    p.write_text(HEADER + "".join(lines))
    return p


def _phased(tmp_path, rows):
    p = tmp_path / "phased_alleles.tsv"
    p.write_text("variant_id\tmolecule_id\tphased_allele\n" + "".join("rsX\t{}\t{}\n".format(m, a) for m, a in rows))
    return p


def _response(n=8, site_exon=(100, 200)):
    mols = []
    for i in range(n):
        mols.append(dict(isoform_id="{}.S1".format(i), final_isoform_id="A" if i < n // 2 else "B", known=True,
                         count=1, cluster_index=0 if i < n // 2 else 1,
                         exon_segments=[dict(start=site_exon[0], end=site_exon[1], type="E"),
                                        dict(start=300, end=400, type="E")]))
    return dict(gene="G", symbol="G", gene_model=dict(chrom="chr1", strand="+", extent=[site_exon[0], 400],
                blocks=[dict(start=site_exon[0], end=site_exon[1], exon_id="E1"), dict(start=300, end=400, exon_id="E2")]),
                panels=[dict(condition="P1", n_molecules=n, molecules=mols)])


def _draw(res, tmp_path, v):
    figs = []
    with patch.object(remote.plt, "close", side_effect=lambda f: figs.append(f)):
        assert remote.render(res, str(tmp_path / "v.pdf"), show_read_labels=False, variant=v)
    return figs[-1]


def _hex(p):
    return "#%02X%02X%02X" % tuple(int(round(255 * c)) for c in p.get_facecolor()[:3])


def _marks(fig):
    return [p for p in fig.axes[0].patches if isinstance(p, Rectangle) and p.get_zorder() == 6]


def test_indel_marks_take_the_allele_class_colour(tmp_path):
    v = remote.load_variant_alleles(_table(tmp_path, [("0.S1", "REF"), ("1.S1", "ALT"), ("2.S1", "OTHER"),
                                                      ("3.S1", "NOT_SPANNED")], ref="T", alt="TC"))
    assert v["indel"] is True
    res = _response()
    remote.attach_variant_alleles(res, v)
    fills = sorted(_hex(p) for p in _marks(_draw(res, tmp_path, v)) if p.get_facecolor()[3] > 0)
    assert fills == sorted([remote.INDEL_CLASS_COLORS["REF"], remote.INDEL_CLASS_COLORS["ALT"],
                            remote.INDEL_CLASS_COLORS["OTHER"]])


def test_phased_reads_fill_the_allele_column_in_a_tint(tmp_path):
    v = remote.load_variant_alleles(_table(tmp_path, [("0.S1", "REF"), ("1.S1", "ALT"), ("2.S1", "NOT_SPANNED"),
                                                      ("3.S1", "SPLICE")]))
    v["phased"] = remote.load_phased_alleles(_phased(tmp_path, [("2.S1", "ALT"), ("3.S1", "REF"), ("5.S1", "REF"),
                                                                ("0.S1", "ALT")]), v)
    res = _response()
    stats = remote.attach_variant_alleles(res, v, sort_by_allele=True)
    # 0.S1 shows REF at the site, so its phased allele does not replace the observed one
    assert stats["P1"]["ALT_PHASED"] == 1 and stats["P1"]["REF_PHASED"] == 2
    fig = _draw(res, tmp_path, v)
    filled = [p for p in _marks(fig) if p.get_facecolor()[3] > 0]
    x_col = min(p.get_x() for p in filled)
    column = sorted(_hex(p) for p in filled if abs(p.get_x() - x_col) < 1e-6)
    ref, alt = v["colors"]["A"], v["colors"]["G"]
    assert column == sorted([ref, alt, remote.phased_tint(alt), remote.phased_tint(ref), remote.phased_tint(ref)])
    texts = [t.get_text() for t in fig.axes[0].texts]
    assert any("phased" in t for t in texts)


def test_variant_outside_the_drawn_isoforms_draws_the_column_only(tmp_path):
    v = remote.load_variant_alleles(_table(tmp_path, [("0.S1", "NOT_SPANNED")], pos=5000))
    v["phased"] = remote.load_phased_alleles(_phased(tmp_path, [("0.S1", "ALT"), ("1.S1", "REF")]), v)
    res = _response()
    remote.attach_variant_alleles(res, v)
    fig = _draw(res, tmp_path, v)
    filled = [p for p in _marks(fig) if p.get_facecolor()[3] > 0]
    assert len(filled) == 2 and len({round(p.get_x(), 6) for p in filled}) == 1
    assert any("outside the drawn isoforms" in t.get_text() for t in fig.axes[0].texts)


def test_mark_is_at_most_a_third_of_a_short_exon_and_inside_it(tmp_path):
    v = remote.load_variant_alleles(_table(tmp_path, [("0.S1", "REF"), ("1.S1", "ALT"), ("4.S1", "ALT")], pos=150))
    res = _response(site_exon=(146, 154))          # 9 bp exon around the site
    remote.attach_variant_alleles(res, v)
    fig = _draw(res, tmp_path, v)
    marks = [p for p in _marks(fig) if p.get_facecolor()[3] > 0]
    exons = [p for p in fig.axes[0].patches if isinstance(p, Rectangle) and p.get_zorder() != 6
             and p.get_facecolor()[3] > 0]
    assert len(marks) == 3
    for m in marks:
        cx, cy = m.get_x() + m.get_width() / 2, m.get_y() + m.get_height() / 2
        host = [e for e in exons if e.get_x() - 1e-6 <= cx <= e.get_x() + e.get_width() + 1e-6
                and e.get_y() - 1e-6 <= cy <= e.get_y() + e.get_height() + 1e-6]
        assert host, "mark not on a read block"
        e = min(host, key=lambda r: r.get_width())
        assert m.get_width() <= max(0.6, e.get_width() / 3.0) + 1e-6
        assert e.get_x() - 1e-6 <= m.get_x() and m.get_x() + m.get_width() <= e.get_x() + e.get_width() + 1e-6


def test_wide_exon_keeps_the_default_mark_width(tmp_path):
    v = remote.load_variant_alleles(_table(tmp_path, [("0.S1", "REF")], pos=150))
    res = _response()
    remote.attach_variant_alleles(res, v)
    fig = _draw(res, tmp_path, v)
    marks = [p for p in _marks(fig) if p.get_facecolor()[3] > 0]
    assert len(marks) == 1
    exon_w = max(p.get_width() for p in fig.axes[0].patches if isinstance(p, Rectangle) and p.get_zorder() != 6
                 and p.get_facecolor()[3] > 0 and p.get_x() <= marks[0].get_x() <= p.get_x() + p.get_width())
    assert exon_w / 3.0 > marks[0].get_width()       # the block is wide: the default width applies
