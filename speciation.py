"""
Allopatric Speciation with Bateson-Dobzhansky-Muller Incompatibilities
======================================================================

WHAT THIS MODELS (and why it is new for this repo)
--------------------------------------------------
The other simulations in this repo (evolution.py, evolution_realistic.py,
evolution_ecosystem.py) model evolution WITHIN an already-distinct species:
traits drift and respond to selection, but one population stays one population.
They openly do NOT show a species SPLITTING INTO TWO. This file fills that gap.
It models ALLOPATRIC SPECIATION: how one population becomes two reproductively
isolated species - i.e. how a NEW species is born.

ALLOPATRIC SPECIATION IN PLAIN ENGLISH (OpenStax Biology 2e, Section 18.2,
"Formation of New Species")
--------------------------------------------------------------------------
"Allo-" = other, "-patric" = place: speciation that happens when populations
are geographically SEPARATED. A river changes course, a mountain rises, a
founder group colonizes an island - whatever the cause, a single interbreeding
population is split into two groups (here called deme A and deme B) that can no
longer freely interbreed. This separation is the BARRIER.

Once separated, the two demes evolve INDEPENDENTLY. Mutation introduces
different new alleles in each; genetic drift fixes different alleles by chance
in each finite population; and if the two places have different environments,
DIVERGENT (natural) selection pushes them toward different optima. Over many
generations the two gene pools DIVERGE - they become genetically different.

THE BIOLOGICAL SPECIES CONCEPT
------------------------------
Under the biological species concept, two groups are different SPECIES when
they are REPRODUCTIVELY ISOLATED: they can no longer produce viable, fertile
offspring together. Genetic divergence alone is not speciation; speciation is
complete only when interbreeding would fail. So we must track not just how
different the gene pools are, but whether a hybrid between them would survive.

BATESON-DOBZHANSKY-MULLER (BDM) INCOMPATIBILITIES - the mechanism of isolation
------------------------------------------------------------------------------
How does genetic divergence TURN INTO reproductive isolation without either
population ever passing through an "unfit" stage? The classic answer is the
BDM model. Alleles that work fine on their OWN genetic background can be
incompatible when combined in a HYBRID. Suppose ancestral genotype is "ab".
Lineage A evolves "Ab" (new allele A, fine with b). Lineage B evolves "aB"
(new allele B, fine with a). Neither lineage ever had a problem - but a hybrid
carries both A and B together for the FIRST TIME, and the A-B combination is
deleterious. Each independently fixed difference can be incompatible with
differences fixed in the other lineage, so the number of potential incompatible
PAIRS grows roughly with (number of fixed differences choose 2) - the
"snowball effect". Hybrid fitness therefore collapses as divergence grows, and
reproductive isolation climbs toward 1. When hybrids can essentially no longer
form, the two demes are two species.

WHY A BARRIER (REDUCED GENE FLOW) IS WHAT ALLOWS THIS - and gene flow prevents it
---------------------------------------------------------------------------------
GENE FLOW is the movement of alleles between populations via migrating,
interbreeding individuals (OpenStax Biology 2e, Section 19.2, "Population
Genetics"). Gene flow is HOMOGENIZING: every migrant that breeds drags the two
gene pools back together, erasing the differences that drift, mutation and
divergent selection are trying to build. So:

    * BARRIER (migration rate m = 0): no gene flow -> the demes diverge freely
      -> BDM incompatibilities accumulate -> reproductive isolation -> SPECIATION.
    * GENE FLOW (m large): the demes are continuously re-mixed -> divergence
      stays low -> few incompatibilities -> NO speciation.

This is the central claim of Section 18.2, and this simulation demonstrates it
by running BOTH scenarios and comparing them.

WHAT YOU WILL SEE / WHAT IT VALIDATES
-------------------------------------
Two scenarios are run from an identical starting population:
    (1) WITH BARRIER  (m = 0)        -> expect divergence to rise and
                                         reproductive isolation I to reach >= 0.95
                                         within T generations: speciation COMPLETES.
    (2) WITH GENE FLOW (m large)     -> expect divergence to stay low and I to
                                         stay near 0: speciation does NOT happen.
A console VALIDATION block prints PASS/FAIL for each, plus an optional
drift-only sanity check. Then matplotlib panels show D(t) and I(t) for both
runs, the speciation threshold and the generation it is crossed, and a small
lineage-splitting diagram. Repo style: visuals AND numbers.

Run (interactive plots):   python speciation.py
Run (headless validation): set MPLBACKEND=Agg  then  python speciation.py

-------------------------------------------------------------------------------
REFERENCES  (full bibliography in REFERENCES.bib / docs/REFERENCES.md)
-------------------------------------------------------------------------------
  * Bateson, W. (1909). Heredity and variation in modern lights. In Darwin and
    Modern Science (pp. 85-101). Cambridge UP.
  * Dobzhansky, T. (1937). Genetics and the Origin of Species. Columbia UP.
  * Muller, H.J. (1942). Isolating mechanisms, evolution, and temperature.
    Biological Symposia 6, 71-125.  -> together, the "BDM" incompatibility model.
  * Coyne, J.A. & Orr, H.A. (2004). Speciation. Sinauer.
Maps to OpenStax Biology 2e Section 18.2 (formation of new species).
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation  # available for animated view

# ----------------------------------------------------------------------
# Tunable parameters (all the knobs of the model live here)
# ----------------------------------------------------------------------
L = 40            # number of biallelic loci in each genome (alleles are 0/1)
Ne = 60           # individuals per deme (finite -> genetic drift acts)
MU = 0.002        # per-locus, per-generation mutation rate (0 <-> 1 flips)
M_BARRIER = 0.0   # migration fraction WITH a full geographic barrier (no gene flow)
M_GENEFLOW = 0.20 # migration fraction in the GENE-FLOW scenario (demes keep mixing)
M_SECONDARY = 0.03 # weak gene flow after SECONDARY CONTACT (s > m: selection holds)
SEL = 0.10        # divergent-selection strength: A favored toward 0, B toward 1
DELTA = 0.06      # BDM severity: fitness cost factor per incompatible locus-pair
T = 600           # number of generations to simulate
SEED = 12         # RNG seed for reproducibility

ISO_THRESHOLD = 0.95   # reproductive isolation at which we call speciation complete

# Fraction of loci under divergent selection (the rest evolve neutrally by
# drift + mutation). Deme A is pushed toward allele 0 at these loci, deme B
# toward allele 1, modelling two different environments.
SEL_FRACTION = 0.5

rng = np.random.default_rng(SEED)


# ----------------------------------------------------------------------
# Core model
# ----------------------------------------------------------------------
class Deme:
    """A finite population of Ne genomes, each L biallelic (0/1) loci."""

    def __init__(self, genomes):
        self.g = genomes  # shape (Ne, L), dtype int8, values in {0, 1}

    @property
    def freq(self):
        """Allele-1 frequency at every locus, shape (L,)."""
        return self.g.mean(axis=0)


def founder_population(rng):
    """One ancestral population, later split into two identical demes.

    Loci start polymorphic (random 0/1) so drift has variation to act on
    immediately, the way a real outbred population would.
    """
    return (rng.random((Ne, L)) < 0.5).astype(np.int8)


def fitness(genomes, optimum):
    """Selection fitness of each genome given the LOCAL environmental optimum.

    `optimum` is a length-L array (0 or 1, or NaN for neutral loci). Fitness
    rises with the fraction of selected loci that MATCH the local optimum:
        w = 1 + SEL * (fraction matching the local optimum)
    Neutral loci (optimum NaN) do not contribute. Returns shape (n,) > 0.
    """
    sel_mask = ~np.isnan(optimum)
    if not sel_mask.any():
        return np.ones(genomes.shape[0])
    opt = optimum[sel_mask].astype(np.int8)
    match = (genomes[:, sel_mask] == opt)         # (n, n_sel) bool
    frac = match.mean(axis=1)                     # (n,)
    return 1.0 + SEL * frac


def reproduce(deme, optimum, rng, mu=MU):
    """Make the next generation of Ne individuals.

    Sexual reproduction with free recombination: each offspring picks two
    parents (weighted by fitness = selection) and inherits each locus
    independently from one parent or the other. Choosing Ne offspring from
    Ne parents with replacement is exactly the finite-population (Wright-Fisher
    style) sampling that produces genetic DRIFT. `mu` is the per-locus mutation
    rate (passed through so a 'no mutation' scenario is genuinely mu = 0)."""
    n = deme.g.shape[0]
    w = fitness(deme.g, optimum)
    p = w / w.sum()

    mom = rng.choice(n, size=Ne, p=p)
    dad = rng.choice(n, size=Ne, p=p)
    # Per-locus inheritance: True -> take mom's allele, False -> dad's.
    take_mom = rng.random((Ne, L)) < 0.5
    kids = np.where(take_mom, deme.g[mom], deme.g[dad]).astype(np.int8)

    # Mutation: flip each allele with probability mu.
    if mu > 0.0:
        flip = rng.random((Ne, L)) < mu
        kids ^= flip.astype(np.int8)

    deme.g = kids
    return deme


def migrate(demeA, demeB, m, rng):
    """Exchange a fraction m of individuals between the two demes (gene flow).

    For each deme, a Binomial(Ne, m) number of individuals are replaced by
    randomly chosen individuals copied from the other deme. m = 0 means a full
    barrier (no gene flow); large m keeps the demes effectively mixed.
    """
    if m <= 0.0:
        return
    nA = rng.binomial(Ne, m)
    nB = rng.binomial(Ne, m)
    if nA > 0:
        idx_dst = rng.choice(Ne, size=nA, replace=False)
        idx_src = rng.choice(Ne, size=nA, replace=True)
        demeA.g[idx_dst] = demeB.g[idx_src]
    if nB > 0:
        idx_dst = rng.choice(Ne, size=nB, replace=False)
        idx_src = rng.choice(Ne, size=nB, replace=True)
        demeB.g[idx_dst] = demeA.g[idx_src]


def divergence(demeA, demeB):
    """Genetic divergence D = mean over loci of |freq_A - freq_B|, in [0, 1]."""
    return np.abs(demeA.freq - demeB.freq).mean()


def n_fixed_differences(demeA, demeB):
    """Count loci that are TRULY fixed for opposite alleles: one deme exactly
    all-0 and the other exactly all-1. Reported for the narrative (the count of
    hard, completed differences); the isolation calculation below uses the
    threshold-free expected measure instead."""
    fa, fb = demeA.freq, demeB.freq
    diff = ((fa == 0.0) & (fb == 1.0)) | ((fa == 1.0) & (fb == 0.0))
    return int(diff.sum())


def per_locus_divergence(demeA, demeB):
    """Per-locus BETWEEN-deme differentiation d_i = |freq_A - freq_B|, in [0, 1].

    This is the right threshold-free weight for a 'difference a hybrid must
    combine': it is 0 when the demes match (even if both are polymorphic) and
    rises to 1 only at a true opposite-fixation. (Using the chance two random
    gametes differ would instead count within-deme heterozygosity, scoring
    identical demes as different -- a bug we avoid here.)"""
    return np.abs(demeA.freq - demeB.freq)


def reproductive_isolation(demeA, demeB):
    """Reproductive isolation I via the BDM (snowball) model, in [0, 1].

    Rather than thresholding each locus as 'fixed or not' (an arbitrary 0.9
    cutoff), we weight each locus by its between-deme differentiation
    d_i = |freq_A - freq_B| and take the EXPECTED number of incompatible
    locus-PAIRS,
        E[pairs] = sum_{i<j} d_i d_j = ( (sum_i d_i)^2 - sum_i d_i^2 ) / 2,
    the threshold-free analog of C(k, 2). Hybrid viability is multiplicative
    across those incompatible pairs and isolation is its complement:
        hybrid_fitness = (1 - DELTA) ** E[pairs];   I = 1 - hybrid_fitness.
    I is 0 for identical demes and rises smoothly toward 1 as they diverge.
    """
    d = per_locus_divergence(demeA, demeB)
    s1 = d.sum()
    s2 = np.square(d).sum()
    expected_pairs = max(0.0, (s1 * s1 - s2) / 2.0)
    hybrid_fitness = (1.0 - DELTA) ** expected_pairs
    return 1.0 - hybrid_fitness, n_fixed_differences(demeA, demeB)


# ----------------------------------------------------------------------
# Running a full scenario
# ----------------------------------------------------------------------
def run_scenario(m, sel_on, mu, seed, label, contact_gen=None, m_after=0.0):
    """Run one allopatric scenario for T generations.

    Both demes are seeded from the SAME founder genomes (one ancestral
    population) so any later divergence is caused only by the dynamics, not by
    different starting points.

    `contact_gen` enables a SECONDARY-CONTACT scenario: migration is `m` until
    generation `contact_gen`, then `m_after` afterwards. With m=0 before contact
    and m_after>0, an isolated pair of demes diverges behind a barrier and then
    meets again -- and ongoing divergent selection (s > m) resists the gene flow
    that would otherwise homogenize them (migration-selection balance, the
    substrate for reinforcement).

    Returns a dict of time series and the completion generation (or None).
    """
    local_rng = np.random.default_rng(seed)
    founder = founder_population(local_rng)
    demeA = Deme(founder.copy())
    demeB = Deme(founder.copy())

    # Divergent-selection optima. Selected loci: A favored toward 0, B toward 1.
    optA = np.full(L, np.nan)
    optB = np.full(L, np.nan)
    if sel_on:
        n_sel = int(round(SEL_FRACTION * L))
        sel_loci = local_rng.choice(L, size=n_sel, replace=False)
        optA[sel_loci] = 0
        optB[sel_loci] = 1

    gens, D_hist, I_hist, k_hist = [], [], [], []
    complete_gen = None

    for t in range(T + 1):
        D = divergence(demeA, demeB)
        I, k = reproductive_isolation(demeA, demeB)
        gens.append(t)
        D_hist.append(D)
        I_hist.append(I)
        k_hist.append(k)
        if complete_gen is None and I >= ISO_THRESHOLD:
            complete_gen = t

        if t == T:
            break

        # Secondary contact: migration switches from m to m_after at contact_gen.
        m_eff = m if (contact_gen is None or t < contact_gen) else m_after

        # One generation: reproduce within each deme, then exchange migrants.
        reproduce(demeA, optA, local_rng, mu)
        reproduce(demeB, optB, local_rng, mu)
        migrate(demeA, demeB, m_eff, local_rng)

    return {
        "label": label,
        "m": m,
        "contact_gen": contact_gen,
        "gens": np.array(gens),
        "D": np.array(D_hist),
        "I": np.array(I_hist),
        "k": np.array(k_hist),
        "complete_gen": complete_gen,
        "demeA": demeA,
        "demeB": demeB,
    }


# ----------------------------------------------------------------------
# Self-validation
# ----------------------------------------------------------------------
def validate(barrier, geneflow, drift_only, secondary=None):
    """Print a VALIDATION block and return overall pass/fail.

    If `secondary` (a secondary-contact scenario) is supplied, an extra check
    verifies that prior divergence plus ongoing selection retains far more
    isolation than continuous gene flow ever allows."""
    line = "=" * 70
    print(line)
    print("VALIDATION  -  allopatric speciation vs gene flow")
    print(line)

    # (1) WITH BARRIER: divergence rises and isolation completes speciation.
    b_div = barrier["D"][-1]
    b_iso = barrier["I"][-1]
    b_done = barrier["complete_gen"] is not None
    p1 = b_done and b_div > 0.3
    print("\n[1] WITH BARRIER (m = {:.2f}, divergent selection ON)".format(barrier["m"]))
    print("    final genetic divergence D      = {:.3f}  (rose from ~0)".format(b_div))
    print("    final reproductive isolation I  = {:.3f}".format(b_iso))
    print("    fixed differences at end (k)    = {:d}".format(int(barrier["k"][-1])))
    if b_done:
        print("    speciation completed (I >= {:.2f}) at generation = {:d}".format(
            ISO_THRESHOLD, barrier["complete_gen"]))
    else:
        print("    speciation did NOT reach I >= {:.2f} within T = {:d}".format(
            ISO_THRESHOLD, T))
    print("    --> {}: barrier produces two reproductively isolated species".format(
        "PASS" if p1 else "FAIL"))

    # (2) WITH GENE FLOW: divergence stays low, isolation near 0, no speciation.
    g_div = geneflow["D"][-1]
    g_iso = geneflow["I"][-1]
    g_done = geneflow["complete_gen"] is not None
    p2 = (not g_done) and g_div < 0.3 and g_iso < 0.5
    print("\n[2] WITH GENE FLOW (m = {:.2f})".format(geneflow["m"]))
    print("    final genetic divergence D      = {:.3f}  (stays low)".format(g_div))
    print("    final reproductive isolation I  = {:.3f}".format(g_iso))
    print("    fixed differences at end (k)    = {:d}".format(int(geneflow["k"][-1])))
    print("    speciation completed?           = {}".format("YES" if g_done else "NO"))
    print("    --> {}: gene flow homogenizes the demes and PREVENTS speciation".format(
        "PASS" if p2 else "FAIL"))
    print("        (OpenStax Biology 2e 18.2: gene flow opposes divergence)")

    # (3) SANITY: barrier + no mutation + no selection still diverges by DRIFT.
    d_div = drift_only["D"][-1]
    d_div0 = drift_only["D"][0]
    p3 = d_div > d_div0 + 0.05
    print("\n[3] SANITY: barrier, NO mutation, NO selection -> drift alone")
    print("    divergence D: start = {:.3f}  ->  end = {:.3f}".format(d_div0, d_div))
    print("    --> {}: finite Ne drift alone still drives the demes apart".format(
        "PASS" if p3 else "FAIL"))

    # (4) SECONDARY CONTACT: diverge behind a barrier, then meet under weak gene
    #     flow. Ongoing divergent selection (s > m) keeps the demes apart, so far
    #     more isolation survives than continuous gene flow ever permits. (This is
    #     migration-selection balance -- the substrate for reinforcement, not yet
    #     the evolution of assortative mating itself.)
    p4 = True
    if secondary is not None:
        cg = secondary["contact_gen"]
        i_pre = secondary["I"][cg]          # isolation built up behind the barrier
        i_end = secondary["I"][-1]          # isolation surviving after contact
        p4 = i_pre > 0.9 and i_end > geneflow["I"][-1] + 0.3 and i_end > 0.3
        print("\n[4] SECONDARY CONTACT (barrier to gen {:d}, then m = {:.2f}, selection ON)"
              .format(cg, M_SECONDARY))
        print("    isolation built behind barrier   = {:.3f}".format(i_pre))
        print("    isolation surviving contact      = {:.3f}".format(i_end))
        print("    vs continuous gene flow          = {:.3f}".format(geneflow["I"][-1]))
        print("    --> {}: selection (s>m) holds divergence that gene flow alone would erase"
              .format("PASS" if p4 else "FAIL"))

    overall = p1 and p2 and p3 and p4
    print("\n" + line)
    print("OVERALL: {}".format("ALL CHECKS PASS" if overall else "SOME CHECKS FAILED"))
    print(line + "\n")
    return overall


# ----------------------------------------------------------------------
# Visualization
# ----------------------------------------------------------------------
def make_figure(barrier, geneflow):
    fig = plt.figure(figsize=(13, 8), constrained_layout=False)
    fig.suptitle("Allopatric Speciation with BDM Incompatibilities\n"
                 "barrier (no gene flow) splits one species into two; "
                 "gene flow prevents it",
                 fontsize=13, fontweight="bold")

    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1], hspace=0.35, wspace=0.25)
    ax_D = fig.add_subplot(gs[0, 0])
    ax_I = fig.add_subplot(gs[0, 1])
    ax_tree = fig.add_subplot(gs[1, 0])
    ax_freq = fig.add_subplot(gs[1, 1])

    cb, cg = "#1f77b4", "#d62728"  # barrier=blue, geneflow=red

    # --- Panel: genetic divergence D(t) ---
    ax_D.plot(barrier["gens"], barrier["D"], color=cb, lw=2,
              label="barrier  (m={:.2f})".format(barrier["m"]))
    ax_D.plot(geneflow["gens"], geneflow["D"], color=cg, lw=2,
              label="gene flow (m={:.2f})".format(geneflow["m"]))
    ax_D.set_title("Genetic divergence  D(t) = mean |freq_A - freq_B|")
    ax_D.set_xlabel("generation")
    ax_D.set_ylabel("divergence D  (0=identical, 1=fully diverged)")
    ax_D.set_ylim(-0.02, 1.02)
    ax_D.legend(loc="center right", fontsize=8)
    ax_D.grid(alpha=0.3)

    # --- Panel: reproductive isolation I(t) ---
    ax_I.plot(barrier["gens"], barrier["I"], color=cb, lw=2,
              label="barrier  (m={:.2f})".format(barrier["m"]))
    ax_I.plot(geneflow["gens"], geneflow["I"], color=cg, lw=2,
              label="gene flow (m={:.2f})".format(geneflow["m"]))
    ax_I.axhline(ISO_THRESHOLD, color="k", ls="--", lw=1)
    ax_I.text(0.02 * T, ISO_THRESHOLD + 0.01,
              "speciation complete (I >= {:.2f})".format(ISO_THRESHOLD), fontsize=8)
    if barrier["complete_gen"] is not None:
        g = barrier["complete_gen"]
        ax_I.axvline(g, color=cb, ls=":", lw=1.5)
        ax_I.text(g + 5, 0.35, "two species\nat gen {}".format(g),
                  color=cb, fontsize=8)
    ax_I.set_title("Reproductive isolation  I(t) = 1 - hybrid fitness (BDM)")
    ax_I.set_xlabel("generation")
    ax_I.set_ylabel("isolation I  (0=interbreed, 1=can't)")
    ax_I.set_ylim(-0.02, 1.05)
    ax_I.legend(loc="center right", fontsize=8)
    ax_I.grid(alpha=0.3)

    # --- Panel: lineage-splitting (tree) diagram for the barrier run ---
    ax_tree.set_title("Lineage splitting (barrier run)")
    ax_tree.axis("off")
    g = barrier["complete_gen"]
    split_x = 0.15
    ax_tree.plot([0.0, split_x], [0.5, 0.5], color="k", lw=3)            # ancestor
    ax_tree.plot([split_x, 0.95], [0.5, 0.78], color=cb, lw=3)           # deme A
    ax_tree.plot([split_x, 0.95], [0.5, 0.22], color=cb, lw=3)           # deme B
    ax_tree.plot([split_x, split_x], [0.22, 0.78], color="gray",
                 lw=1, ls=":")
    ax_tree.text(split_x, 0.92, "barrier appears\n(allopatry begins)",
                 ha="center", fontsize=8, color="gray")
    ax_tree.text(0.02, 0.55, "one\nancestral\nspecies", fontsize=8)
    label_done = ("speciation\ncomplete @ gen {}".format(g) if g is not None
                  else "diverging\n(not complete)")
    ax_tree.text(0.96, 0.80, "species A", fontsize=9, color=cb, va="center")
    ax_tree.text(0.96, 0.20, "species B", fontsize=9, color=cb, va="center")
    ax_tree.text(0.55, 0.5, label_done, ha="center", fontsize=8, color=cb)
    ax_tree.set_xlim(0, 1.25)
    ax_tree.set_ylim(0, 1)

    # --- Panel: per-deme final allele-frequency strips (barrier run) ---
    ax_freq.set_title("Final allele frequencies per locus (barrier run)")
    fa = barrier["demeA"].freq.reshape(1, -1)
    fb = barrier["demeB"].freq.reshape(1, -1)
    strip = np.vstack([fa, fb])
    im = ax_freq.imshow(strip, aspect="auto", cmap="coolwarm",
                        vmin=0, vmax=1, interpolation="nearest")
    ax_freq.set_yticks([0, 1])
    ax_freq.set_yticklabels(["deme A", "deme B"])
    ax_freq.set_xlabel("locus")
    cbar = fig.colorbar(im, ax=ax_freq, fraction=0.08, pad=0.02)
    cbar.set_label("allele-1 frequency", fontsize=8)

    # --- Live numbers (text box, end-state of barrier run) ---
    b = barrier
    txt = ("LIVE NUMBERS  (barrier run, final generation)\n"
           "generation        : {gen}\n"
           "divergence D      : {D:.3f}\n"
           "isolation I       : {I:.3f}\n"
           "fixed diffs k     : {k}\n"
           "speciation done?  : {done}").format(
        gen=b["gens"][-1], D=b["D"][-1], I=b["I"][-1], k=int(b["k"][-1]),
        done=("YES (gen {})".format(b["complete_gen"])
              if b["complete_gen"] is not None else "NO"))
    fig.text(0.005, 0.005, txt, fontsize=8, family="monospace",
             va="bottom", ha="left",
             bbox=dict(boxstyle="round", fc="#f5f5f5", ec="gray"))

    fig.subplots_adjust(left=0.07, right=0.97, top=0.88, bottom=0.13)
    return fig


# ----------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------
def main():
    # Scenario 1: full geographic barrier + divergent selection -> speciation.
    barrier = run_scenario(m=M_BARRIER, sel_on=True, mu=MU, seed=SEED,
                           label="barrier")
    # Scenario 2: strong gene flow (same selection) -> no speciation.
    geneflow = run_scenario(m=M_GENEFLOW, sel_on=True, mu=MU, seed=SEED,
                            label="gene flow")
    # Scenario 3 (sanity): barrier, no mutation, no selection -> drift only.
    drift_only = run_scenario(m=M_BARRIER, sel_on=False, mu=0.0, seed=SEED,
                              label="drift only")
    # Scenario 4: secondary contact -- diverge behind a barrier, then meet again
    # under weak gene flow; ongoing divergent selection (s > m) holds the line.
    secondary = run_scenario(m=0.0, sel_on=True, mu=MU, seed=SEED,
                             label="secondary contact",
                             contact_gen=T // 2, m_after=M_SECONDARY)

    ok = validate(barrier, geneflow, drift_only, secondary)

    fig = make_figure(barrier, geneflow)
    return ok, fig


if __name__ == "__main__":
    ok, fig = main()
    plt.show()
