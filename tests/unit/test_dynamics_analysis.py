"""
test_dynamics_analysis.py

DD-100 Slice 2: pure-math correctness checks for `ResidueCovarianceAnalyzer`
/`DCCMAnalyzer`'s shared computation (`_residue_covariance`), using
hand-built synthetic position arrays -- no MDAnalysis/GROMACS involved.
The real, MDAnalysis-backed alignment + PCA path (`PCAAnalyzer`,
`_aligned_universe`) is validated end-to-end against a real production
trajectory in tests/integration/test_analysis_engine_real.py, since a
meaningful synthetic trajectory for PCA/alignment would just
reimplement MDAnalysis's own machinery.
"""

from __future__ import annotations

import numpy as np
import pytest

from dock2md.dynamics_analysis import _residue_covariance


def test_residue_covariance_diagonal_is_variance():
    """
    Two residues, three frames, hand-computable by hand: residue 0
    fluctuates along x with values [-1, 0, 1] (variance 2/3), residue 1
    is stationary (variance 0), and they move together (perfect
    positive covariance) along x.
    """

    positions = np.array([
        [[-1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]],
        [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
        [[1.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
    ])
    cov = _residue_covariance(positions)

    assert cov.shape == (2, 2)
    assert cov[0, 0] == pytest.approx(2.0 / 3.0)
    assert cov[1, 1] == pytest.approx(2.0 / 3.0)
    # Perfectly co-moving residues -> covariance equals variance.
    assert cov[0, 1] == pytest.approx(2.0 / 3.0)
    assert cov[0, 1] == cov[1, 0]


def test_residue_covariance_uncorrelated_residues_are_zero():
    """Residue 0 fluctuates along x, residue 1 fluctuates along y -- orthogonal, zero covariance."""

    positions = np.array([
        [[-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]],
        [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
    ])
    cov = _residue_covariance(positions)
    assert cov[0, 1] == pytest.approx(0.0)


def test_dccm_diagonal_is_one_and_bounded():
    positions = np.random.default_rng(0).normal(size=(50, 5, 3))
    cov = _residue_covariance(positions)
    variance = np.diagonal(cov)
    dccm = cov / np.sqrt(np.outer(variance, variance))

    assert np.allclose(np.diagonal(dccm), 1.0)
    assert dccm.min() >= -1.0 - 1e-9
    assert dccm.max() <= 1.0 + 1e-9
