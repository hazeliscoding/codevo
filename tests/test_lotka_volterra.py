"""Lotka-Volterra predator-prey & competition vs. analytic theory.

References: Lotka (1925), Volterra (1926), Hardin (1960), MacArthur & Levins
(1967). See docs/REFERENCES.md.
"""
import numpy as np

import lotka_volterra as lv


def test_self_validation_passes():
    """Module's four checks (conservation, time-average identity, coexistence,
    competitive exclusion) must all PASS."""
    assert lv.run_validation()


def test_predator_prey_conserved_quantity_is_constant():
    """The Lotka-Volterra orbit conserves V(x,y)=d*x - c*ln x + b*y - a*ln y.
    Integrating the orbit (module's own a,b,c,d constants), V must barely drift."""
    deriv = lv.predator_prey_deriv  # uses PP_A..PP_D module constants
    _, Y = lv.rk4_integrate(deriv, [lv.PP_X0, lv.PP_Y0], 0.002, 40.0)
    V = lv.pp_conserved(Y[:, 0], Y[:, 1])
    rel_drift = (V.max() - V.min()) / abs(np.mean(V))
    assert rel_drift < 0.02


def test_competition_coexistence_reaches_predicted_equilibrium():
    """When both invasion criteria hold, the two competitors settle on the
    analytic interior equilibrium."""
    r1 = r2 = 1.0
    K1, K2 = 1000.0, 800.0
    a12, a21 = 0.4, 0.5  # coexistence: a12 < K1/K2 and a21 < K2/K1
    n1_eq, n2_eq = lv.competition_equilibrium(K1, K2, a12, a21)
    assert n1_eq > 0 and n2_eq > 0
    deriv = lv.make_competition_deriv(r1, r2, K1, K2, a12, a21)
    _, Y = lv.rk4_integrate(deriv, [50.0, 50.0], 0.05, 400.0)
    assert np.isclose(Y[-1, 0], n1_eq, rtol=0.02)
    assert np.isclose(Y[-1, 1], n2_eq, rtol=0.02)


def test_competitive_exclusion_drives_one_species_extinct():
    """A strong competitor (Hardin 1960): species 2 should be excluded toward 0
    while species 1 approaches its carrying capacity."""
    r1 = r2 = 1.0
    K1 = K2 = 1000.0
    a12, a21 = 0.3, 1.8  # species 1 wins; a21 > K2/K1 violates 2's persistence
    deriv = lv.make_competition_deriv(r1, r2, K1, K2, a12, a21)
    _, Y = lv.rk4_integrate(deriv, [50.0, 50.0], 0.05, 600.0)
    assert Y[-1, 1] < 1.0          # species 2 excluded
    assert Y[-1, 0] > 0.9 * K1     # species 1 near K
