"""Cohort layout must preserve all RNA while avoiding sparse-panel inflation."""
from copy import deepcopy
from unittest.mock import patch
import pytest
from altanalyze3.components.visualization.isv_web import isv_web_remote as remote


def response():
    panels=[]
    for label,n in [('Healthy',66),('Pre',41),('Post',45),('AML',45)]:
        rows=[]
        for i in range(n):
            rows.append(dict(isoform_id=f'{label}_{i}',final_isoform_id='A' if i%2 else 'B',
                known=True,count=1,cluster_index=i%2,color_index=i%2,
                exon_segments=[dict(start=100,end=200,type='E'),dict(start=300,end=400,type='E')]))
        panels.append(dict(condition=label,n_molecules=n,molecules=rows))
    return dict(gene='G',symbol='G',gene_model=dict(chrom='chr1',strand='+',extent=[100,400],
        blocks=[dict(start=100,end=200,exon_id='E1'),dict(start=300,end=400,exon_id='E2')]),panels=panels)


def panel_boxes(fig):
    return [p.get_height() for p in fig.axes[0].patches
            if p.get_x()==6 and p.get_width()==1088 and p.get_facecolor()[:3]==(1.,1.,1.)]


def test_equal_height_render_keeps_every_read_and_input_unchanged(tmp_path):
    source=response();before=deepcopy(source);figures=[]
    with patch.object(remote.plt,'close',side_effect=lambda fig: figures.append(fig)):
        assert remote.render(source,str(tmp_path/'equal.pdf'),show_read_labels=False,equal_panel_heights=True)
    assert source==before
    boxes=panel_boxes(figures[-1]);assert len(boxes)==4 and min(boxes)>0
    assert boxes==pytest.approx([boxes[0]]*4)
    # Header counts remain real depth; no downsampling or cohort removal.
    labels=[t.get_text() for t in figures[-1].axes[0].texts]
    for count in [66,41,45]:assert any(f'{count} reads' in t for t in labels)


def test_default_layout_and_cli_are_backward_compatible(tmp_path):
    source=response();figures=[]
    with patch.object(remote.plt,'close',side_effect=lambda fig: figures.append(fig)):
        remote.render(source,str(tmp_path/'default.pdf'),show_read_labels=False)
        remote.render(source,str(tmp_path/'explicit_default.pdf'),show_read_labels=False,equal_panel_heights=False)
    assert panel_boxes(figures[-2])==panel_boxes(figures[-1])
    args=remote.build_arg_parser().parse_args(['--run_dir',str(tmp_path),'--gene','G','--equal-panel-heights'])
    with patch.object(remote,'render',return_value=True) as draw:
        assert remote._render_selected(args,source,str(tmp_path/'cli.pdf'),None)
    assert draw.call_args.kwargs['equal_panel_heights'] is True
    assert draw.call_args.args[0] is source


def empty_group_response():
    source=response()
    source['panels'][1]=dict(condition='Pre',n_molecules=0,molecules=[])
    return source


def test_keep_empty_panels_draws_every_group_with_a_zero_read_note(tmp_path):
    # Trans-splicing ISV (2026-12-10): a group whose reads all fail the display filter vanished from the
    # four-group figure (IGHJ6/IGHD lost MDS-pre-other). The opt-in keeps its panel and says it is empty.
    source=empty_group_response();before=deepcopy(source);figures=[]
    with patch.object(remote.plt,'close',side_effect=lambda fig: figures.append(fig)):
        assert remote.render(source,str(tmp_path/'kept.pdf'),show_read_labels=False,
                             equal_panel_heights=True,keep_empty_panels=True)
    assert source==before
    boxes=panel_boxes(figures[-1]);assert len(boxes)==4
    labels=[t.get_text() for t in figures[-1].axes[0].texts]
    assert labels.count('Pre')==1 and any('0 reads' in t for t in labels)
    assert any(t.startswith('No reads drawn') for t in labels)


def test_empty_panels_are_dropped_by_default_and_all_empty_writes_nothing(tmp_path):
    figures=[]
    with patch.object(remote.plt,'close',side_effect=lambda fig: figures.append(fig)):
        assert remote.render(empty_group_response(),str(tmp_path/'default.pdf'),show_read_labels=False)
    assert len(panel_boxes(figures[-1]))==3
    none=response()
    for p in none['panels']:
        p.update(n_molecules=0,molecules=[])
    assert remote.render(none,str(tmp_path/'none.pdf'),show_read_labels=False,keep_empty_panels=True) is False
    assert not (tmp_path/'none.pdf').exists()
    args=remote.build_arg_parser().parse_args(['--run_dir',str(tmp_path),'--gene','G','--keep-empty-panels'])
    with patch.object(remote,'render',return_value=True) as draw:
        assert remote._render_selected(args,response(),str(tmp_path/'cli.pdf'),None)
    assert draw.call_args.kwargs['keep_empty_panels'] is True


def test_shared_row_scale_keeps_absolute_group_differences(tmp_path):
    # Trans-splicing ISV (2026-12-10): per-panel row scaling drew a 41-read group taller than a 66-read group
    # (sparse-row expansion), so the figure hid absolute differences between groups. The opt-in uses one row
    # height in every panel: panel bodies then differ by READ_PX per read, and equal heights only pad.
    source=response();before=deepcopy(source);figures=[]
    with patch.object(remote.plt,'close',side_effect=lambda fig: figures.append(fig)):
        assert remote.render(deepcopy(source),str(tmp_path/'default.pdf'),show_read_labels=False)   # the default layout writes into its input
        assert remote.render(source,str(tmp_path/'shared.pdf'),show_read_labels=False,shared_row_scale=True)
        assert remote.render(source,str(tmp_path/'shared_equal.pdf'),show_read_labels=False,shared_row_scale=True,equal_panel_heights=True)
    assert source==before
    default,shared,shared_equal=(panel_boxes(f) for f in figures[-3:])
    assert default[1]>default[0]          # the defect: 41 reads drawn taller than 66 reads
    n=[66,41,45,45]
    for i in range(1,4):                  # shared: body differences equal READ_PX per read
        assert shared[0]-shared[i]==pytest.approx(remote.READ_PX*(n[0]-n[i]))
    assert shared_equal==pytest.approx([shared_equal[0]]*4)
    args=remote.build_arg_parser().parse_args(['--run_dir',str(tmp_path),'--gene','G','--shared-row-scale'])
    with patch.object(remote,'render',return_value=True) as draw:
        assert remote._render_selected(args,source,str(tmp_path/'cli.pdf'),None)
    assert draw.call_args.kwargs['shared_row_scale'] is True
