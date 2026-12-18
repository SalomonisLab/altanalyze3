import pytest

from altanalyze3.components.fastComm.network_plot import annotate_pair_visual_weights


def test_fastcomm_visual_weights_use_native_scale_and_input_order():
    rows = [{"total_score": value} for value in (9, 3, 5)]
    styled = annotate_pair_visual_weights(rows)
    assert [row["weight"] for row in styled] == pytest.approx([14, 3.2, 5.2])
    assert [row["edge_opacity"] for row in styled] == pytest.approx([.95, .365, .4733333333])
    assert rows == [{"total_score": 9}, {"total_score": 3}, {"total_score": 5}]


def test_fixed_visual_scale_clips_and_keeps_equal_scores_equal():
    rows = [{"total_score": value} for value in (11, 5, 0, 5)]
    styled = annotate_pair_visual_weights(rows, scale=(1, 9))
    assert [row["weight"] for row in styled] == [14, 8, 2, 8]
