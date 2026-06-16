"""Wright-Fisher model: simulation vs. closed-form population-genetics theory.

These tests assert the same predictions the module checks at runtime, plus a few
extra spot-checks of the theory functions. References: Hardy (1908),
Wright (1931), Kimura (1962). See docs/REFERENCES.md.
"""
import numpy as np
import pytest

import wright_fisher as wf


def test_self_validation_passes():
    """The module's own validation (neutral fixation, heterozygosity decay,
    Kimura selection) must all PASS."""
    assert wf.run_validation()


def test_neutral_fixation_probability_equals_p0():
    """Under pure drift, P(fix) == p0 (Wright 1931). Half of replicates starting
    at p0=0.5 should fix; none should still be segregating after long enough."""
    rng = np.random.default_rng(7)
    f = wf.run_wright_fisher(N=50, p0=0.5, s=0.0, u=0.0, v=0.0, R=2000, T=4000, rng=rng)
    fixed, lost, seg = wf.classify(f)
    assert seg == 0, "all neutral replicates should have fixed or been lost"
    assert abs(fixed / 2000 - 0.5) < 0.05


def test_heterozygosity_decays_geometrically():
    """Mean heterozygosity must track H0*(1-1/2N)^t under pure drift."""
    rng = np.random.default_rng(11)
    N, p0 = 100, 0.5
    f = wf.run_wright_fisher(N, p0, s=0.0, u=0.0, v=0.0, R=4000, T=120, rng=rng)
    H_obs = np.mean(2.0 * f * (1.0 - f), axis=1)
    H0 = 2.0 * p0 * (1.0 - p0)
    for g in (10, 60, 120):
        H_pred = wf.neutral_H(H0, N, g)
        assert abs(H_obs[g] - H_pred) / H_pred < 0.10


def test_kimura_neutral_limit():
    """Kimura's fixation formula reduces to p0 as s -> 0."""
    assert wf.kimura_fixation_prob(N=100, s=0.0, p0=0.3) == pytest.approx(0.3)
    assert wf.kimura_fixation_prob(N=100, s=1e-13, p0=0.3) == pytest.approx(0.3, abs=1e-6)


def test_beneficial_allele_fixes_more_than_neutral():
    """A favorable allele (s>0) must fix more often than its frequency, and the
    observed rate must match Kimura's diffusion prediction."""
    rng = np.random.default_rng(3)
    N, p0, s = 100, 0.05, 0.02
    f = wf.run_wright_fisher(N, p0, s=s, u=0.0, v=0.0, R=6000, T=8000, rng=rng)
    fixed, lost, seg = wf.classify(f)
    obs = fixed / 6000
    assert seg == 0
    assert obs > p0
    assert abs(obs - wf.kimura_fixation_prob(N, s, p0)) < 0.10


def test_infinite_population_limit_is_hardy_weinberg():
    """With no forces and effectively no drift (large N), allele frequency does
    not change -- the Hardy-Weinberg null (Hardy 1908)."""
    rng = np.random.default_rng(5)
    f = wf.run_wright_fisher(N=1000000, p0=0.4, s=0.0, u=0.0, v=0.0, R=5, T=50, rng=rng)
    # With 2N = 2e6 gene copies, per-generation sampling noise is ~1e-3; over
    # 50 generations the frequency barely moves from p0 (cf. small-N drift).
    assert np.allclose(f[-1], 0.4, atol=0.01)
