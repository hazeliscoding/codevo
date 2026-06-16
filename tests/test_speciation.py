"""Allopatric speciation via Bateson-Dobzhansky-Muller incompatibilities.

References: Bateson (1909), Dobzhansky (1937), Muller (1942), Coyne & Orr (2004).
See docs/REFERENCES.md.
"""
import numpy as np
import pytest

import speciation as sp


@pytest.fixture(scope="module")
def scenarios():
    """Run the three canonical scenarios once and share across tests."""
    barrier = sp.run_scenario(m=sp.M_BARRIER, sel_on=True, mu=sp.MU, seed=sp.SEED, label="barrier")
    geneflow = sp.run_scenario(m=sp.M_GENEFLOW, sel_on=True, mu=sp.MU, seed=sp.SEED, label="geneflow")
    drift = sp.run_scenario(m=sp.M_BARRIER, sel_on=False, mu=0.0, seed=sp.SEED, label="drift")
    return barrier, geneflow, drift


def test_self_validation_passes(scenarios):
    barrier, geneflow, drift = scenarios
    assert sp.validate(barrier, geneflow, drift)


def test_barrier_produces_reproductive_isolation(scenarios):
    """A full barrier + divergent selection: genetic divergence and reproductive
    isolation both climb well above their starting values."""
    barrier = scenarios[0]
    assert barrier["D"][-1] > barrier["D"][0]
    assert barrier["I"][-1] > 0.5


def test_gene_flow_prevents_speciation(scenarios):
    """Strong migration homogenizes the demes: isolation stays near zero and far
    below the barrier case."""
    barrier, geneflow, _ = scenarios
    assert geneflow["I"][-1] < 0.1
    assert geneflow["I"][-1] < barrier["I"][-1]


def test_drift_alone_diverges_without_selection(scenarios):
    """Sanity (Wright 1931): even with no mutation and no selection, an isolated
    pair of demes diverges by drift alone."""
    drift = scenarios[2]
    assert drift["D"][-1] > drift["D"][0]
