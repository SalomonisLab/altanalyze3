"""ISV consumes pinned domain placements without changing native identities."""
from copy import deepcopy
import csv
import hashlib
import json
import pytest
from altanalyze3.components.iso2function.plotting.isv_architecture import load_architectures, select_tracks, layout_tracks


def bundle(tmp_path):
    feature=dict(feature_type='Domain', description='DNA binding', provider='reviewed_uniprot_snapshot',
                 feature_id='P:1', reference_protein='P', display_id='annotation_1', A_start=21, A_end=160,
                 B_native_segments=[[21, 100]], status='partial')
    plans=[dict(pair=dict(gene_symbol='G', isoform_A='A', isoform_B='B'),features=[feature])]
    (tmp_path/'plot_data.json').write_text(json.dumps(plans))
    rows=[]
    for iid,n in [('A',200),('B',100)]:
        for start,end,label,color in [(0,50,'E1','#e04f60'),(50,n,'E2','#4488bb')]:
            rows.append(dict(gene_symbol='G',isoform_id=iid,protein_aa=n,reported_aa=n,protein_sha256=iid*64,
                             source_nmd='Not-NMD',aa_start0=start,aa_end0=end,color=color,
                             exon_label=label,exon_label_status='assigned'))
    with (tmp_path/'coding_exon_coordinates.tsv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
    (tmp_path/'annotation_display_audit.tsv').write_text('complete source audit\n')
    manifest=dict(status='complete',plot_style='compact',coding_exon_map={'path':'pinned-map'},
                  source_manifest_sha256='f'*64,selection={},outputs={})
    for name in ['plot_data.json','coding_exon_coordinates.tsv','annotation_display_audit.tsv']:
        manifest['outputs'][name]=hashlib.sha256((tmp_path/name).read_bytes()).hexdigest()
    (tmp_path/'figure_manifest.json').write_text(json.dumps(manifest))
    return load_architectures(tmp_path)


def test_complete_native_roster_and_partial_domains_keep_original_coordinates(tmp_path):
    b=bundle(tmp_path);before=deepcopy(b);tracks=select_tracks(b,['B','A'],'G')
    assert [t['isoform_id'] for t in tracks]==['B','A'] and b==before
    assert tracks[0]['features'][0]['segments']==[(21,100)]
    assert tracks[0]['features'][0]['partial'] and not tracks[1]['features'][0]['partial']
    layout=layout_tracks(tracks,1000)
    exons=[p for p in layout['primitives'] if p.get('role')=='coding_exon']
    assert sum(p['width'] for p in exons if p['isoform_id']=='B')==500
    assert sum(p['width'] for p in exons if p['isoform_id']=='A')==1000
    assert any(p.get('text')=='DNA binding (partial)' for p in layout['primitives'])
    assert len([p for p in layout['primitives'] if p.get('role')=='exon_label'])==4


@pytest.mark.parametrize(('accession', 'archived_description', 'name'), [
    ('PF07140', 'Interferon_gamma_pox/mammal', 'IFNGR1 D2 domain'),
    ('PF09294', 'Interferon/interleukin_rcp_dom', 'Interferon/interleukin receptor domain'),
    ('Domain', 'A long source domain name stays readable on the annotation track',
     'A long source domain name stays readable on the annotation track'),
    ('Domain', 'HMG box', 'HMG box'),
])
def test_archived_numbered_features_use_names_in_both_tracks(tmp_path, accession, archived_description, name):
    b = bundle(tmp_path)
    b['plans'][0]['features'][0].update(feature_type=accession, description=archived_description, display_id='annotation_2')
    layout = layout_tracks(select_tracks(b, ['A', 'B']), 550)
    labels = [p['text'] for p in layout['primitives'] if p.get('role') == 'feature_label']
    assert labels == [name, name + ' (partial)']


def test_unmatched_and_ambiguous_native_models_fail_without_shrinking_selection(tmp_path):
    b=bundle(tmp_path)
    with pytest.raises(ValueError,match='No audited'):select_tracks(b,['A','MISSING'])
    with pytest.raises(ValueError,match='unique'):select_tracks(b,['A','A'])
    with pytest.raises(ValueError,match='different gene'):select_tracks(b,['A'],'WRONG')
    alternate=deepcopy(b['plans'][0]);alternate['features'][0]['A_end']=150;b['plans'].append(alternate)
    with pytest.raises(ValueError,match='ambiguous'):select_tracks(b,['A','B'])


def test_modified_cache_or_unresolved_coding_exon_is_rejected(tmp_path):
    bundle(tmp_path)
    (tmp_path/'plot_data.json').write_text('[]')
    with pytest.raises(ValueError,match='unpinned'):load_architectures(tmp_path)


def test_tiny_exon_keeps_true_width_and_literal_label_in_a_legible_key(tmp_path):
    tracks=select_tracks(bundle(tmp_path),['A','B']);tracks[0]['coding_exons'][0]['end']=.01
    layout=layout_tracks(tracks,1000)
    block=next(p for p in layout['primitives'] if p.get('role')=='coding_exon' and p['isoform_id']=='A')
    assert block['width']==pytest.approx(.01*1000/max(t['protein_aa'] for t in tracks))
    assert any(p.get('role')=='small_exon_key' and tracks[0]['coding_exons'][0]['label'] in p['text']
               for p in layout['primitives'])


def test_unplaced_annotations_are_explicit_and_never_called_absent(tmp_path):
    b=bundle(tmp_path);b['plans'][0]['features'][0].update(A_start='',A_end='',status='ambiguous_placement')
    tracks=select_tracks(b,['A','B']);layout=layout_tracks(tracks,1000)
    assert all(t['unplaced']==['annotation_1'] and not t['features'] for t in tracks)
    assert len([p for p in layout['primitives'] if p.get('text','').startswith('Unplaced annotations:')])==2
    assert not any('Not in this protein' in p.get('text','') for p in layout['primitives'])


def essential_bundle(tmp_path, placeable):
    """A panel whose only annotation is an essential DNA-binding class, placed on A or not placeable at all."""
    b=bundle(tmp_path)
    f=b['plans'][0]['features'][0]
    f.update(essential_class='DNA_BINDING',class_label='DNA-binding',class_display='DNA-binding',
             class_color='#1F78B4',class_priority='1',reference_start=117,reference_end=139)
    if not placeable:
        f.update(A_start='',A_end='',B_native_segments=[],status='unplaced_annotation')
    return b


def test_unplaceable_essential_class_is_drawn_on_a_reference_row(tmp_path):
    """Nathan, 2026-10-25: IKZF1 Pro-B-1 showed no DNA-binding bar because no isoform could place it."""
    tracks=select_tracks(essential_bundle(tmp_path,placeable=False),['A','B'],'G')
    assert [t['isoform_id'] for t in tracks]==['A','B','P']
    reference=tracks[-1]
    assert reference['reference'] and reference['coding_exons']==[] and reference['protein_aa']==139
    assert [f['segments'] for f in reference['features']]==[[(117,139)]]
    assert reference['features'][0]['essential_class']=='DNA_BINDING'
    layout=layout_tracks(tracks,1000)
    bars=[p for p in layout['primitives'] if p.get('role')=='protein_feature' and p.get('essential')]
    assert len(bars)==1 and bars[0]['isoform_id']=='P'
    assert any(p.get('role')=='reference_backbone' for p in layout['primitives'])
    assert any(p.get('text')=='DNA-binding' for p in layout['primitives'])
    assert any(p.get('text','').startswith('P (reference)') for p in layout['primitives'])


def test_placed_essential_class_adds_no_reference_row(tmp_path):
    """Panels that already draw their essential bars keep exactly the tracks they had."""
    tracks=select_tracks(essential_bundle(tmp_path,placeable=True),['A','B'],'G')
    assert [t['isoform_id'] for t in tracks]==['A','B']
    assert not any(t.get('reference') for t in tracks)


def test_one_reference_row_per_essential_class(tmp_path):
    """IKZF1 carried the same zinc fingers on ten reference proteins; one row per class is drawn."""
    from copy import deepcopy as _dc
    b=essential_bundle(tmp_path,placeable=False)
    first=b['plans'][0]['features'][0]
    second=_dc(first);second.update(feature_id='Q:1',display_id='annotation_2',reference_protein='Q',
                                    reference_start=117,reference_end=139)
    third=_dc(first);third.update(feature_id='P:2',display_id='annotation_3',reference_start=145,reference_end=167)
    b['plans'][0]['features']=[first,second,third]
    tracks=select_tracks(b,['A','B'],'G')
    references=[t for t in tracks if t.get('reference')]
    assert [t['isoform_id'] for t in references]==['P']
    assert sorted(f['segments'][0] for f in references[0]['features'])==[(117,139),(145,167)]


def test_adjacent_essential_labels_are_packed_at_their_drawn_bold_width():
    # ZNF587 (2026-12-10): two essential labels 6 aa apart were packed into one
    # lane from their regular-weight width, then drawn bold and overlapped (matplotlib 3.9.2 at 100 dpi; 3.10 at 72 dpi).
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from itertools import combinations
    from altanalyze3.components.iso2function.plotting.isv_architecture import draw_matplotlib
    def feature(i, a, b):
        return dict(label='DNA-binding%d' % i, segments=[(a, b)], partial=False, feature_id='annotation_%d' % i,
                    description='DNA binding', provider='protein_features', reference_protein='P',
                    color='#4488bb', essential_class='DNA_BINDING')
    def track(iid, n, features):
        return dict(isoform_id=iid, protein_aa=n, reported_aa=str(n), features=features, unplaced=[],
                    coding_exons=[dict(start=0., end=float(n), color='#e04f60', label='E1')])
    tracks = [track('A', 198, [feature(1, 42, 64), feature(2, 70, 97)]), track('B', 431, [])]
    layout = layout_tracks(tracks, 1282, 1.45)
    for dpi in (72, 100):
        fig = plt.figure(figsize=(1400 / 72, (layout['height'] + 40) / 72), dpi=dpi)
        ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 1400); ax.set_ylim(layout['height'] + 40, 0)
        labels = [a for a in draw_matplotlib(ax, layout, 20, 20) if a.get_gid() == 'feature_label']
        fig.canvas.draw(); renderer = fig.canvas.get_renderer()
        assert len(labels) == 2
        for first, second in combinations(labels, 2):
            assert not first.get_window_extent(renderer).overlaps(second.get_window_extent(renderer)), dpi
        plt.close(fig)


def test_identical_feature_bars_are_drawn_once_and_distinct_positions_kept():
    # 2026-12-10: CASP5/CASP4 drew 53 'Protease' rows on 2 positions, one per reference protein of the family.
    from altanalyze3.components.iso2function.plotting.isv_architecture import _collapse_duplicate_features
    row = lambda fid, label, segs, partial=False, ess='': dict(feature_id=fid, label=label, segments=segs, partial=partial,
                                                              essential_class=ess)
    features = [row('a', 'Protease', [[10, 20]]), row('b', 'Protease', [[10, 20]]), row('c', 'Protease', [[30, 40]]),
                row('d', 'Protease', [[10, 20]], partial=True), row('e', 'CARD', [[10, 20]]),
                row('f', 'Protease', [[10, 20]], ess='Catalytic'), row('g', 'Protease', [[30, 40]])]
    kept = _collapse_duplicate_features(features)
    assert [f['feature_id'] for f in kept] == ['a', 'c', 'd', 'e', 'f']
    assert kept[0]['merged_feature_ids'] == ['b'] and kept[1]['merged_feature_ids'] == ['g']
    assert all('merged_feature_ids' not in f for f in kept[2:])
    assert _collapse_duplicate_features([]) == []


def test_stacked_feature_labels_do_not_touch_other_feature_bars():
    # 2026-12-10: at 15 pt lanes the label of each stacked feature ran into the bar of the lane above (PPBP/PF4: 27 of 38 labels).
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from altanalyze3.components.iso2function.plotting.isv_architecture import layout_tracks, draw_matplotlib
    feats = [dict(key=['t', 'd%d' % i, 'p'], feature_id='f%d' % i, label='Chemokine_IL8-like_dom', description='d', provider='p',
                  reference_protein='r', segments=[[10, 60]], partial=bool(i % 2), essential_class='', color='#4884BC')
             for i in range(8)]
    track = dict(gene_symbol='G', isoform_id='ENST00000000001', protein_aa=100, reported_aa='', features=feats, unplaced=[],
                 unplaced_text='', coding_exons=[dict(start=0, end=100, label='E1', color='#E9B940')])
    for scale in (1.0, 1.45):
        lay = layout_tracks([track], 600, scale)
        fig = plt.figure(figsize=(700 / 72, (lay['height'] + 60) / 72)); ax = fig.add_axes([0, 0, 1, 1])
        ax.set_xlim(-50, 650); ax.set_ylim(lay['height'] + 30, -30); ax.axis('off')
        artists = draw_matplotlib(ax, lay, 0, 0); fig.canvas.draw(); renderer = fig.canvas.get_renderer()
        bars = [(a, p) for a, p in zip(artists, lay['primitives']) if p.get('role') == 'protein_feature']
        labels = [a for a, p in zip(artists, lay['primitives']) if p.get('role') == 'feature_label']
        assert len(labels) == len(bars) == 8
        hits = 0
        for text in labels:
            tb = text.get_window_extent(renderer)
            for bar, _ in bars:
                bb = bar.get_window_extent(renderer)
                hits += tb.x0 < bb.x1 and tb.x1 > bb.x0 and tb.y0 < bb.y1 and tb.y1 > bb.y0
        plt.close(fig)
        assert hits == 0, (scale, hits)


def test_missing_legacy_name_cannot_be_drawn_as_a_domain(tmp_path):
    b = bundle(tmp_path)
    legacy = 'F' + str(2)  # Historical input only
    feature = b['plans'][0]['features'][0]
    feature.update(feature_type='PF12345', description=legacy, display_id=legacy)
    with pytest.raises(ValueError, match='Missing domain name'):
        select_tracks(b, ['A', 'B'])
    feature.update(provider='uniprot_features', description='DOMAIN-' + legacy)
    with pytest.raises(ValueError, match='Missing domain name'):
        select_tracks(b, ['A', 'B'])
    feature.update(description='DOMAIN-Receptor recognition domain')
    tracks = select_tracks(b, ['A', 'B'])
    assert all(t['features'][0]['label'] == 'Receptor recognition domain' for t in tracks)


def test_cached_tracks_require_real_names_even_when_unplaced(tmp_path):
    tracks = select_tracks(bundle(tmp_path), ['A', 'B'])
    track = tracks[0]
    old_key = 'F' + str(8)
    track['features'][0]['label'] = old_key
    with pytest.raises(ValueError, match='Missing domain name'):
        layout_tracks(tracks, 550)
    track.update(features=[], unplaced=[old_key])
    for text in ['', old_key, old_key + ' x2']:
        track['unplaced_text'] = text
        with pytest.raises(ValueError, match='Missing domain name'):
            layout_tracks(tracks, 550)
