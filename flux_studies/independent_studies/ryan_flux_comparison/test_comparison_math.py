#!/usr/bin/env python3
"""Small numerical checks of aggregation and covariance normalization."""
import numpy as np
from compare_flux_outputs import rebin_matrix, common_edges, metrics, ratio

old = np.array([0.0, 1.0, 2.0, 4.0])
new = np.array([0.0, 2.0, 4.0])
f = np.array([1.0, 3.0, 2.0])
A = rebin_matrix(old, new, True)
assert np.allclose(A @ f, [2.0, 2.0])
assert np.isclose(np.diff(new) @ (A @ f), np.diff(old) @ f)
assert np.allclose(rebin_matrix(old, new, False) @ f, [4.0, 2.0])
assert np.allclose(common_edges(old, np.array([0.0, 2.0, 3.0, 4.0])), [0.0, 2.0, 4.0])
C = 0.04 * np.outer(f, f)
m = metrics(f, C, np.diff(old))
assert np.isclose(m["integral_sigma"] / m["integral"], 0.2)
assert np.nanmax(abs(m["shape_fractional_error"])) < 1e-8
assert np.isnan(ratio(np.array([1.0]), np.array([0.0]))[0])
try:
    rebin_matrix(old, np.array([0.0, 1.5, 4.0]), True)
except ValueError:
    pass
else:
    raise AssertionError("A split input bin was accepted")
print(
    "PASS: exact rebinning, integral preservation, normalization covariance removal, zero-bin masking."
)
