"""Replicator dynamics & evolutionarily stable strategies.

References: Maynard Smith & Price (1973), Maynard Smith (1982), Hofbauer &
Sigmund (1998). See docs/REFERENCES.md.
"""
import numpy as np

import replicator_game as rg


def test_self_validation_passes():
    """Module's checks (Hawk-Dove ESS, Prisoner's Dilemma defection, Stag-Hunt
    bistability) must all PASS."""
    assert rg.run_validation()


def test_hawk_dove_converges_to_ess_from_any_start():
    """Hawk-Dove has a stable interior ESS at x* = V/C (fraction Hawk). Every
    interior start must converge to it."""
    A, _ = rg.payoff_matrix("HAWK_DOVE")
    x_star = rg.V / rg.C
    for x0 in (0.05, 0.3, 0.7, 0.95):
        _, x = rg.integrate(x0, A)
        assert abs(x[-1] - x_star) < 1e-3


def test_hawk_dove_analytic_equilibrium_is_stable():
    A, _ = rg.payoff_matrix("HAWK_DOVE")
    x_star, stable = rg.analytic_interior_eq(A)
    assert abs(x_star - rg.V / rg.C) < 1e-9
    assert stable


def test_prisoners_dilemma_cooperation_collapses():
    """Defection dominates: cooperation frequency -> 0 from any interior start."""
    A, _ = rg.payoff_matrix("PRISONERS")
    for x0 in (0.2, 0.5, 0.9):
        _, x = rg.integrate(x0, A)
        assert x[-1] < 1e-2


def test_stag_hunt_is_bistable():
    """Stag Hunt is a coordination game: below the basin threshold the population
    collapses to all-Hare (x->0); above it, it locks into all-Stag (x->1)."""
    A, _ = rg.payoff_matrix("STAG_HUNT")
    _, x_low = rg.integrate(0.1, A)
    _, x_high = rg.integrate(0.9, A)
    assert x_low[-1] < 1e-2
    assert x_high[-1] > 1.0 - 1e-2
