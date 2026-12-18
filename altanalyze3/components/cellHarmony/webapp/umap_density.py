"""Bounded mapped-cell density for display on the existing atlas coordinates.

This only colours placed cells; it does not refit, project, select or move them.
The denominator is the number of displayed cells with finite coordinates.
"""
from __future__ import annotations

import numpy as np
from scipy.ndimage import gaussian_filter


RED_DENSITY_COLORS = ("#fee5d9", "#fcae91", "#fb6a4a", "#cb181d", "#67000d")
REFERENCE_GREY = "#dedede"


def mapped_cell_density(x, y, bounds=None, *, bins=256, sigma=1.5):
    """Percent of displayed cells per smoothed bin; O(cells + bins squared).

    Bin geometry and smoothing width use the fixed complete-parent extent, so
    filtering a sample never recentres the map or changes the kernel bandwidth.
    A fraction, rather than raw counts, avoids scaling colour by upload size.
    Every supplied point receives a value in its original order.
    """
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    if x.ndim != 1 or y.shape != x.shape or not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError("Density display requires matched, finite coordinate vectors.")
    if bounds is None:
        bounds = ({"x": [float(x.min()), float(x.max())], "y": [float(y.min()), float(y.max())]}
                  if len(x) else {"x": [0., 0.], "y": [0., 0.]})
    limits = np.asarray([bounds["x"], bounds["y"]], dtype=float)
    if limits.shape != (2, 2) or not np.isfinite(limits).all() or (np.diff(limits) < 0).any():
        raise ValueError("Density display bounds must be finite and ordered.")
    half_span = max(float(np.max(limits[:, 1] - limits[:, 0])), 1e-6) / 2
    extent = half_span + max(.08 * half_span, .5)
    center = limits.mean(axis=1)
    ranges = [(float(c - extent), float(c + extent)) for c in center]
    info = {"method": "Gaussian-smoothed histogram", "bins": bins, "sigma_bins": sigma,
            "bounds": {"x": list(ranges[0]), "y": list(ranges[1])},
            "n_cells": len(x), "unit": "% of displayed mapped cells per smoothed bin",
            "colors": list(RED_DENSITY_COLORS), "color_min": 0., "color_max": 0.}
    if not len(x):
        return np.empty(0), info
    if any((values < lo).any() or (values > hi).any() for values, (lo, hi) in zip((x, y), ranges)):
        raise ValueError("Parent density bounds do not cover every displayed cell.")
    counts, _, _ = np.histogram2d(x, y, bins=bins, range=ranges)
    surface = gaussian_filter(counts, sigma=sigma, mode="constant") * (100. / len(x))
    indices = [np.clip(((values - lo) / (hi - lo) * bins).astype(int), 0, bins - 1)
               for values, (lo, hi) in zip((x, y), ranges)]
    values = surface[indices[0], indices[1]]
    info["color_max"] = float(values.max())
    return values, info
