"""The coalescent: genealogy statistics vs. Kingman/Watterson closed forms.

References: Kingman (1982), Watterson (1975). See docs/REFERENCES.md.
"""
import numpy as np

import coalescent as co


def test_self_validation_passes():
    assert co.run_validation()


def test_expected_tmrca_formula():
    # E[T_MRCA] = 2(1 - 1/n); for n=2 it is 1, and it approaches 2 as n grows.
    assert co.expected_tmrca(2) == 1.0
    assert co.expected_tmrca(1000) < 2.0
    assert co.expected_tmrca(1000) > co.expected_tmrca(10)


def test_simulated_tmrca_and_length_match_theory():
    rng = np.random.default_rng(0)
    t, L, _ = co.simulate_many(15, 6000, 0.0, rng)
    assert abs(t.mean() - co.expected_tmrca(15)) / co.expected_tmrca(15) < 0.05
    assert abs(L.mean() - co.expected_length(15)) / co.expected_length(15) < 0.05


def test_segregating_sites_watterson():
    rng = np.random.default_rng(1)
    n, theta = 25, 10.0
    _, _, S = co.simulate_many(n, 10000, theta, rng)
    assert abs(S.mean() - co.expected_seg_sites(n, theta)) / co.expected_seg_sites(n, theta) < 0.06
