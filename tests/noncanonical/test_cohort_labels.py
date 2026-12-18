"""Cohort and healthy-group labels come from the run, not from the KINNEX study (ONT-AML, 2026-12-06).

report_stream.py hard-coded COHORTS = ['young', 'aged', 'MDS', 'AML'], so REPORT.json counted 0 libraries
for the ONT-AML cohorts AML_MDS (77), K562 (9) and normal_sorted (23). oncofusion/combine.py hard-coded
HEALTHY = {'young', 'aged'}, so reads_healthy was 0 in every documented fusion row. Both modules run on
import, so the functions are taken by ast, as in test_report_stream_contig_edge.py.
"""
import ast
from pathlib import Path

import pytest

from altanalyze3.components.long_read.noncanonical import pipeline

PKG = Path(__file__).resolve().parents[2] / 'altanalyze3/components/long_read/noncanonical'


def _function(path, name):
    tree = ast.parse(path.read_text())
    fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == name)
    ns = {}
    exec(compile(ast.Module(body=[fn], type_ignores=[]), str(path), 'exec'), ns)
    return ns[name]


def test_report_cohorts_keep_kinnex_columns_and_add_run_labels():
    cohort_labels = _function(PKG / 'xchr/report_stream.py', 'cohort_labels')
    kinnex = {f'L{i}': {'cohort': c} for i, c in enumerate(['AML', 'young', 'MDS', 'aged', 'AML'])}
    assert cohort_labels(kinnex) == ['young', 'aged', 'MDS', 'AML']
    ont = {'a': {'cohort': 'AML_MDS'}, 'b': {'cohort': 'K562'}, 'c': {'cohort': 'normal_sorted'}, 'd': {'cohort': 'AML_MDS'}}
    assert cohort_labels(ont) == ['young', 'aged', 'MDS', 'AML', 'AML_MDS', 'K562', 'normal_sorted']


def test_combine_healthy_groups_default_and_override():
    healthy_groups = _function(PKG / 'oncofusion/combine.py', 'healthy_groups')
    base = ['combine.py', 'out', 'ref', 'genome.fa', 'metadata.tsv', 'ref.gff']
    assert healthy_groups(base) == {'young', 'aged'}
    assert healthy_groups(base + ['']) == {'young', 'aged'}
    assert healthy_groups(base + ['normal_sorted']) == {'normal_sorted'}
    assert healthy_groups(base + ['young,aged,normal_sorted']) == {'young', 'aged', 'normal_sorted'}


def test_pipeline_passes_config_healthy_groups():
    assert pipeline.healthy_groups_arg({}) == 'young,aged'
    assert pipeline.healthy_groups_arg({'healthy_groups': ['normal_sorted']}) == 'normal_sorted'
    for bad in ([], 'normal_sorted', ['a,b'], ['']):
        with pytest.raises(ValueError):
            pipeline.healthy_groups_arg({'healthy_groups': bad})


class _Captured(Exception):
    pass


def test_aggregate_hands_healthy_groups_to_combine(monkeypatch, tmp_path):
    seen = []

    def capture(command, log, config, cwd=None):
        seen.append(command)
        raise _Captured   # stop before the later aggregate steps, which need a real source roster

    monkeypatch.setattr(pipeline, 'require_sources', lambda config: None)
    monkeypatch.setattr(pipeline, 'prepare_metadata', lambda config: None)
    monkeypatch.setattr(pipeline, '_complete_or_run', lambda done, config, inputs, run, outputs: run())
    monkeypatch.setattr(pipeline, 'run_command', capture)
    import altanalyze3.components.long_read.noncanonical.onco_profile as onco
    monkeypatch.setattr(onco, 'prepare', lambda config: tmp_path)
    config = dict(output=str(tmp_path), modalities=['oncofusion'], reference='ref', genome='g.fa',
                  reference_gff='r.gff', healthy_groups=['normal_sorted'])
    with pytest.raises(_Captured):
        pipeline.aggregate(config)
    assert len(seen) == 1
    assert 'altanalyze3.components.long_read.noncanonical.oncofusion.combine' in seen[0]
    assert seen[0][-1] == 'normal_sorted'
