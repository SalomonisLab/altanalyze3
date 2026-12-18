"""The cross-chromosome catalog read threshold is an optional manifest key (default 3)."""
import inspect

import pytest

from altanalyze3.components.long_read.noncanonical import xchr_catalog
from altanalyze3.components.long_read.noncanonical.manifest import (
    TRANS_SPLICING_MIN_TOTAL_DEFAULT, trans_splicing_min_total)


def test_default_is_the_validated_profile():
    assert TRANS_SPLICING_MIN_TOTAL_DEFAULT == 3
    assert trans_splicing_min_total({}) == 3


@pytest.mark.parametrize('value', [1, 2, 5])
def test_manifest_value_is_used(value):
    assert trans_splicing_min_total({'trans_splicing_min_total': value}) == value


@pytest.mark.parametrize('value', [0, -1, '1', 1.0, True, None])
def test_invalid_values_are_refused(value):
    with pytest.raises(ValueError):
        trans_splicing_min_total({'trans_splicing_min_total': value})


def test_catalog_reads_the_manifest_not_a_constant():
    source = inspect.getsource(xchr_catalog.run)
    assert 'min_total=3' not in source
    assert 'min_total=trans_splicing_min_total(config)' in source
    assert source.count('min_total=min_total') == 3
