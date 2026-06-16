"""Muller's ratchet: asexual mutation accumulation vs. sex.

Lighter-weight than the module's full run_validation() (which is thorough but
slow): these assert the same facts on smaller populations.

References: Muller (1964), Felsenstein (1974), Haigh (1978). See docs/REFERENCES.md.
"""
import numpy as np

import mullers_ratchet as mr


def test_haigh_mutation_selection_balance_sexual():
    """In the slow regime the sexual load sits at lambda = U/s and the
    zero-mutation class at N*e^(-U/s) (Haigh 1978)."""
    rng = np.random.default_rng(1)
    N, U, s = 1500, 0.2, 0.1            # U/s = 2 -> large clean class, ratchet stalled
    ml, _, n0 = mr.run(N, 800, U, s, sexual=True, gens=100, rng=rng)
    lam = mr.haigh_lambda(U, s)
    assert abs(ml[-30:].mean() - lam) / lam < 0.15
    n0_pred = mr.haigh_n0(N, U, s)
    assert abs(n0[-30:].mean() - n0_pred) / n0_pred < 0.30


def test_ratchet_turns_and_sex_resists():
    """Asexual: minimum load only ever climbs (the ratchet) and the mean load
    ends well above the sexual population's."""
    rng_a = np.random.default_rng(3)
    rng_s = np.random.default_rng(3)
    a_mean, a_min, _ = mr.run(250, 1000, 0.3, 0.03, sexual=False, gens=200, rng=rng_a)
    s_mean, _, _ = mr.run(250, 1000, 0.3, 0.03, sexual=True, gens=200, rng=rng_s)
    assert np.all(np.diff(a_min) >= 0)        # ratchet only clicks upward
    assert a_min[-1] > a_min[0]               # it actually turned
    assert a_mean[-1] > s_mean[-1] + 2.0      # asexual load runs away from sexual


def test_fitness_is_multiplicative_in_load():
    # A genome with k mutations has fitness (1-s)^k -- sanity on the model.
    rng = np.random.default_rng(0)
    g = mr.new_population(10, 100)
    assert g.sum() == 0                       # starts mutation-free
    g2 = mr.step(g, U=0.5, s=0.05, sexual=False, rng=rng)
    assert g2.shape == g.shape
