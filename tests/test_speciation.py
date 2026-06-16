"""Allopatric speciation via Bateson-Dobzhansky-Muller incompatibilities.

References: Bateson (1909), Dobzhansky (1937), Muller (1942), Coyne & Orr (2004).
See docs/REFERENCES.md.
"""
import numpy as np
import pytest

import speciation as sp


@pytest.fixture(scope="module")
def scenarios():
    """Run the four scenarios once and share across tests."""
    barrier = sp.run_scenario(m=sp.M_BARRIER, sel_on=True, mu=sp.MU, seed=sp.SEED, label="barrier")
    geneflow = sp.run_scenario(m=sp.M_GENEFLOW, sel_on=True, mu=sp.MU, seed=sp.SEED, label="geneflow")
    drift = sp.run_scenario(m=sp.M_BARRIER, sel_on=False, mu=0.0, seed=sp.SEED, label="drift")
    secondary = sp.run_scenario(m=0.0, sel_on=True, mu=sp.MU, seed=sp.SEED, label="secondary",
                                contact_gen=sp.T // 2, m_after=sp.M_SECONDARY)
    return barrier, geneflow, drift, secondary


def test_self_validation_passes(scenarios):
    barrier, geneflow, drift, secondary = scenarios
    assert sp.validate(barrier, geneflow, drift, secondary)


def test_isolation_is_zero_for_identical_demes(scenarios):
    """The threshold-free isolation measure must be exactly 0 at t=0 (the demes
    are copies of one founder population) -- no spurious isolation from within-
    deme polymorphism."""
    barrier = scenarios[0]
    assert barrier["I"][0] < 1e-9


def test_secondary_contact_retains_isolation(scenarios):
    """Diverge behind a barrier, then meet under weak gene flow: ongoing
    selection (s > m) keeps far more isolation than continuous gene flow."""
    _, geneflow, _, secondary = scenarios
    cg = secondary["contact_gen"]
    assert secondary["I"][cg] > 0.9                     # built up behind the barrier
    assert secondary["I"][-1] > geneflow["I"][-1] + 0.3  # and most of it survives


def test_barrier_produces_reproductive_isolation(scenarios):
    """A full barrier + divergent selection: genetic divergence and reproductive
    isolation both climb well above their starting values."""
    barrier = scenarios[0]
    assert barrier["D"][-1] > barrier["D"][0]
    assert barrier["I"][-1] > 0.5


def test_gene_flow_prevents_speciation(scenarios):
    """Strong migration homogenizes the demes: isolation stays near zero and far
    below the barrier case."""
    barrier, geneflow = scenarios[0], scenarios[1]
    assert geneflow["I"][-1] < 0.1
    assert geneflow["I"][-1] < barrier["I"][-1]


def test_drift_alone_diverges_without_selection(scenarios):
    """Sanity (Wright 1931): even with no mutation and no selection, an isolated
    pair of demes diverges by drift alone."""
    drift = scenarios[2]
    assert drift["D"][-1] > drift["D"][0]
