"""Atlas-density display preserves source coordinates and existing plot modes."""
from importlib import import_module
import io

import numpy as np
import pytest
from fastapi.testclient import TestClient

from altanalyze3.components.cellHarmony.webapp.umap_density import mapped_cell_density, REFERENCE_GREY
from test_parent_plot_context import fixture
from test_plot_transport import unpack

W = import_module('altanalyze3.components.cellHarmony.webapp.app')


def test_dense_regions_darker_and_density_independent_of_upload_size():
    rng=np.random.default_rng(47)
    xy=np.vstack([rng.normal(0,.07,(800,2)),rng.normal(4,.5,(100,2))])
    bounds={'x':[-1,6],'y':[-1,6]}
    before=xy.copy()
    values,info=mapped_cell_density(xy[:,0],xy[:,1],bounds)
    assert np.median(values[:800]) > 10*np.median(values[800:])
    repeated,_=mapped_cell_density(np.tile(xy[:,0],3),np.tile(xy[:,1],3),bounds)
    np.testing.assert_allclose(repeated[:len(xy)],values,rtol=1e-12)
    np.testing.assert_array_equal(xy,before)
    assert np.isfinite(values).all() and (values>0).all() and info['n_cells']==900


@pytest.mark.parametrize('compact',[False,True])
def test_filtered_density_keeps_complete_parent_extent_and_point_identities(monkeypatch,compact):
    cache,meta=fixture(monkeypatch)
    original=W._build_umap_payload(None,meta)
    full=W._build_umap_payload(None,meta,include_density=True,compact=compact)
    assert [{k:v for k,v in p.items() if k!='density_percent'} for p in unpack(full)['query']]==original['query']
    assert full['reference']==original['reference']
    for library in ['one','two','absent']:
        opts=dict(display_filters=[('Library',[library])])
        subset=unpack(W._build_umap_payload(None,meta,include_density=True,compact=compact,**opts))
        legacy=W._build_umap_payload(None,meta,**opts)
        assert subset['coordinate_bounds']==original['coordinate_bounds']
        assert subset['density']['bounds']==full['density']['bounds']
        assert [{k:v for k,v in p.items() if k!='density_percent'} for p in subset['query']]==legacy['query']
        assert subset['density']['n_cells']==len(legacy['query'])
        assert np.isfinite([p['density_percent'] for p in subset['query']]).all()


def test_density_is_opt_in_and_nonfinite_coordinates_remain_reported(monkeypatch):
    cache,meta=fixture(monkeypatch)
    cache['umap_x'][0]=np.nan
    original=W._build_umap_payload(None,meta)
    assert 'density' not in original and all('density_percent' not in p for p in original['query'])
    result=W._build_umap_payload(None,meta,include_density=True)
    assert result['n_cells_selected']==6 and result['n_dropped_no_coordinate']==1
    assert result['density']['n_cells']==5 and len(result['query'])==5


def test_default_browser_axis_controls_keep_atlas_visible_for_density(monkeypatch):
    _,meta=fixture(monkeypatch)
    result=W._build_umap_payload(None,meta,include_density=True,x_field='__umap_1',y_field='__umap_2')
    assert len(result['reference'])==2 and not result['reference_hidden']
    other=W._build_umap_payload(None,meta,include_density=True,x_field='pseudotime',y_field='__umap_2')
    assert not other['reference'] and other['reference_hidden']


def test_both_density_uses_the_supervised_atlas_frame(monkeypatch):
    cache,meta=fixture(monkeypatch,'both')
    cache['branch_embeddings']={'X_umap_supervised':np.column_stack([cache['umap_x'],cache['umap_y']]),
                               'X_umap_unsupervised':np.column_stack([np.arange(6)*100,np.arange(6)*-100])}
    result=W._build_umap_payload(None,meta,include_density=True,coords_key='X_umap_supervised')
    assert len(result['reference'])==2 and not result['reference_hidden']
    np.testing.assert_array_equal([p['x'] for p in result['query']],cache['umap_x'])
    assert result['coordinate_bounds']=={'x':[-40.,80.],'y':[-100.,40.]}


def test_native_h5ad_embedding_density_keeps_atlas_without_coordinate_tsv(monkeypatch):
    cache,meta=fixture(monkeypatch)
    cache['default_coords_key']='X_umap'
    cache['adata'].obsm['X_umap']=np.column_stack([cache['umap_x'],cache['umap_y']])
    result=W._build_umap_payload(None,meta,include_density=True)
    assert len(result['reference'])==2 and not result['reference_hidden']


@pytest.mark.parametrize('n',[0,1,6])
def test_empty_and_degenerate_coordinates(n):
    values,info=mapped_cell_density(np.zeros(n),np.zeros(n))
    assert len(values)==n and np.isfinite(values).all() and info['n_cells']==n


def test_pdf_uses_density_colors_no_population_labels_and_keeps_coordinates(monkeypatch):
    cache,meta=fixture(monkeypatch)
    payload=W._build_umap_payload(None,meta,include_density=True)
    closed=[];close=W.plt.close
    monkeypatch.setattr(W.plt,'close',lambda fig=None:closed.append(fig))
    try:
        result=W._render_umap_pdf(payload,'relative')
        assert result.read(4)==b'%PDF'
        fig=closed[-1];ax=fig.axes[0]
        assert not ax.axison and not ax.texts
        assert W.matplotlib.colors.to_hex(ax.collections[0].get_facecolors()[0])==REFERENCE_GREY
        assert len(ax.collections[1].get_offsets())==len(payload['query'])
        assert np.ptp(ax.collections[1].get_array())>0
        from pypdf import PdfReader
        text=PdfReader(io.BytesIO(result.getvalue())).pages[0].extract_text()
        assert 'Local mapped-cell density' in text and 'reference atlas cells' in text
    finally:
        for fig in closed:
            if hasattr(fig,'axes'):close(fig)


def test_http_density_transport_is_optional_and_lossless(tmp_path,monkeypatch):
    app=W.create_app({'JOB_STORAGE':str(tmp_path/'jobs'),'ISOLATE_JOBS':False})
    cache,meta=fixture(monkeypatch)
    store=app.state.job_store;job=store.create_job('human','fixture',None,[])['job_id']
    store.update_job(job,**meta,status='completed')
    try:
        with TestClient(app) as client:
            plain=client.get(f'/api/jobs/{job}/umap')
            encoded=client.get(f'/api/jobs/{job}/umap?density=true&compact=true')
            assert plain.status_code==encoded.status_code==200
            density=unpack(encoded.json())
            assert density['density']['n_cells']==6
            assert [p['barcode'] for p in density['query']]==[p['barcode'] for p in plain.json()['query']]
            assert 'density' not in plain.json()
            pdf=client.get(f'/api/jobs/{job}/umap/pdf?mode=relative')
            assert pdf.status_code==200 and pdf.content.startswith(b'%PDF')
    finally:app.state.job_runner.executor.shutdown(wait=True)
