"""Quantitative genetics: the breeder's equation R = h^2 * S.

References: Lush (1937), Falconer & Mackay (1996). See docs/REFERENCES.md.
"""
import numpy as np

import quant_genetics as qg


def test_self_validation_passes():
    assert qg.run_validation()


def test_response_equals_h2_times_S():
    """A single selection experiment must land on R/S = realized h^2."""
    rng = np.random.default_rng(0)
    A, B = qg.founder_population(8000, 50, rng)
    V_A = np.var(qg.breeding_values(A, B))
    sE = qg.sigma_E_for_h2(V_A, 0.5)
    out = qg.one_generation(A, B, sE, 0.2, rng)
    assert abs(out["R"] / out["S"] - out["h2"]) < 0.06


def test_zero_heritability_no_response():
    """Monomorphic founders -> V_A = 0 -> no response despite strong selection."""
    rng = np.random.default_rng(2)
    A = np.ones((10000, 40), dtype=int)
    B = np.ones((10000, 40), dtype=int)
    out = qg.one_generation(A, B, 5.0, 0.05, rng)
    assert out["h2"] < 0.02
    # Response is a negligible fraction of the (large) selection differential.
    assert abs(out["R"]) < 0.05 * out["S"]


def test_selection_intensity_is_positive_and_increases_for_smaller_p():
    # Stronger truncation (smaller p) selects a more extreme tail -> larger i.
    assert qg.selection_intensity(0.05) > qg.selection_intensity(0.5) > 0
