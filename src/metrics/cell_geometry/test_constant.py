"""A constant prediction has no cell-cell geometry, even after floating-point centring."""

import sys

import numpy as np

## VIASH START
meta = {"resources_dir": "src/utils"}
## VIASH END

sys.path.append(meta["resources_dir"])
from spatial_mcv import geometry_correlation, geometry_reference

counts = np.array([[8, 1], [1, 8], [3, 6]])
ref = geometry_reference(counts, np.ones_like(counts))
assert ref["true_sq"] > 0

# At depth two, the mean of three identical copies of (0.4, 1.6) can round away from the row.
constant = np.tile([1, 4], (3, 1))
assert geometry_correlation(constant, ref) == 0.0
assert geometry_correlation(constant * np.array([[1], [2], [4]]), ref) == 0.0
assert geometry_correlation(counts, ref) > 0.0
