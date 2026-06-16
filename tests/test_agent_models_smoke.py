"""Headless smoke tests for the individual-based (agent) simulations.

These models are stochastic visual demos with no closed-form oracle, so we test
*structural invariants* rather than exact trajectories: the world must step
without error, time must advance, per-individual arrays must stay aligned, and
the population must remain finite and non-negative. Run headless via the Agg
backend forced in conftest.py.

References (modelling): Falconer & Mackay (1996); Stearns (1992); Gotelli (2008);
Grimm et al. (2006). See docs/REFERENCES.md.
"""
import numpy as np


def test_evolution_simplest_runs_generations_and_records_history():
    import evolution as e
    g0 = e.sim.gen
    # Drive several full generations: forage, then select + reproduce.
    for _ in range(5):
        for _ in range(e.STEPS_PER_GEN):
            e.sim.step_world()
        e.sim.select_and_reproduce()
    assert e.sim.gen == g0 + 5
    assert len(e.sim.hist_pop) >= 5           # one record per generation
    n = len(e.sim.speed)
    # Every per-creature trait array must have the same length.
    assert len(e.sim.size) == n
    assert len(e.sim.sense) == n
    assert n >= 0
    if n > 0:
        assert np.all(np.isfinite(e.sim.speed))


def test_evolution_realistic_advances_time_and_stays_finite():
    import evolution_realistic as r
    t0 = r.sim.t
    for _ in range(300):
        r.sim.step()
    assert r.sim.t == t0 + 300
    n = len(r.sim.energy)
    assert len(r.sim.pos) == n
    assert len(r.sim.age) == n
    assert n >= 0
    # Diploid phenotype traits (properties) are finite when alive.
    if n > 0:
        assert np.all(np.isfinite(r.sim.speed))
        assert np.all(np.isfinite(r.sim.size))
    # Realized-heritability instrumentation: with no environmental variance the
    # size trait is highly heritable, so the offspring~mid-parent slope is high.
    h2 = r.sim.realized_heritability()
    if h2 == h2:  # not NaN (enough breeding pairs accumulated)
        assert 0.5 < h2 < 1.2


def test_evolution_ecosystem_runs_and_keeps_lineage_invariants():
    import evolution_ecosystem as eco
    t0 = eco.sim.t
    for _ in range(400):
        eco.sim.step()
    assert eco.sim.t == t0 + 400
    # Prey/predator are dict-of-arrays; counts must be non-negative ints.
    n_prey = eco.count(eco.sim.prey)
    n_pred = eco.count(eco.sim.pred)
    assert n_prey >= 0 and n_pred >= 0
    # Per-individual prey arrays stay aligned across keys.
    for key in ("energy", "sp_a", "sp_b", "spec", "line"):
        assert len(eco.sim.prey[key]) == n_prey
    # The rescue / immigration floor should prevent total prey extinction.
    assert n_prey > 0
