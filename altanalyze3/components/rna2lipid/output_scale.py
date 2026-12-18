"""Explicit lipid expression encoding, separate from the fitted target space.

The regressors predict z=log2(A). Public expression is x=log2(1+A),
and linear abundance is A. These are lossless changes of representation,
not additional sample normalization or calibration.
"""
from __future__ import annotations

import numpy as np
from scipy.special import logsumexp

PUBLIC_SCALE = 'log2p1'
MODEL_SCALE = 'native_relative_log2'


def native_to_cptt(native_log2):
    """Normalize the complete 202-lipid panel per profile, without overflow."""
    z = _finite(native_log2)
    if z.ndim != 2 or z.shape[1] != 202:
        raise ValueError('Lipid CPTT requires the complete ordered 202-lipid panel.')
    shifted = z - z.max(axis=1, keepdims=True)
    weights = np.exp2(shifted)
    values = 10000. * weights / weights.sum(axis=1, keepdims=True)
    if not np.isfinite(values).all() or np.any(values <= 0):
        raise ValueError('Lipid CPTT cannot retain positive abundances in float64; do not clip or omit features.')
    np.testing.assert_allclose(values.sum(axis=1), 10000., rtol=2e-15, atol=2e-11)
    return values


def cptt_metadata():
    return {**public_metadata(), 'statistical_test_scale': 'log2p1',
            'abundance_units': 'lipid CPTT across the complete 202-lipid panel',
            'feature_panel_total_normalized': True, 'normalization_target_sum': 10000.,
            'normalization_features': 202, 'lipid_output_version': 'CPTT-202-v1'}


def _finite(values):
    values=np.asarray(values,dtype=np.float64)
    if not np.isfinite(values).all():
        raise ValueError('Nonfinite lipid values; preserve the panel and resolve the source.')
    return values


def native_to_expression(native_log2):
    """Stable log2(1+2**z), without materializing potentially huge 2**z."""
    values=_finite(native_log2)
    with np.errstate(under='ignore'):
        result=np.logaddexp2(0.,values)
    if not np.isfinite(result).all() or np.any(result<=0):
        raise ValueError('Positive lipid expression is not representable in float64; do not clip or fill.')
    return result


def expression_to_native(expression):
    """Stable log2(2**x-1), retaining tiny positive expression values."""
    x=_finite(expression)
    if np.any(x<=0):
        raise ValueError('Lipid log2(1+abundance) expression must be strictly positive; do not replace zeros.')
    t=x*np.log(2.)
    with np.errstate(under='ignore'):
        result=(t+np.log(-np.expm1(-t)))/np.log(2.)
    return _finite(result)


def native_to_abundance(native_log2):
    values=_finite(native_log2)
    with np.errstate(over='ignore',under='ignore'):
        result=np.exp2(values)
    if not np.isfinite(result).all() or np.any(result<=0):
        raise ValueError('Positive lipid abundance is not representable in float64; do not clip or fill.')
    return result


def expression_to_abundance(expression):
    x=_finite(expression)
    if np.any(x<=0):
        raise ValueError('Lipid log2(1+abundance) expression must be strictly positive.')
    with np.errstate(over='ignore',under='ignore'):
        result=np.expm1(x*np.log(2.))
    if not np.isfinite(result).all() or np.any(result<=0):
        raise ValueError('Positive lipid abundance is not representable in float64; do not clip or fill.')
    return result


def mean_native_log2(native_log2,axis=0):
    values=_finite(native_log2)
    if not values.shape[axis]:raise ValueError('Cannot average an empty lipid group.')
    return logsumexp(values*np.log(2.),axis=axis)/np.log(2.)-np.log2(values.shape[axis])


def public_metadata():
    return {'expression_scale':PUBLIC_SCALE,'log_base':2.,'log_pseudocount':1.,
            'prediction_target_scale':MODEL_SCALE,'statistical_test_scale':MODEL_SCALE,
            'linear_inverse':'expm1(expression * ln(2))',
            'abundance_units':'model-relative lipid abundance',
            'BH_policy':'full_panel_no_abundance_filter',
            'feature_panel_total_normalized':False,'lipid_expression_dtype':'float64'}
