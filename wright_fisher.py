"""
THE WRIGHT-FISHER MODEL  -  Population Genetics You Can Prove
============================================================

This is the rigorous, mathematical counterpart to the agent-based simulations
in this repo (evolution_ecosystem.py, evolution_realistic.py, evolution.py).
Those programs let you WATCH evolution emerge from individual creatures. This
one instead tracks a single gene across a whole population and shows that the
behaviour you watched is exactly what closed-form theory predicts -- and it
PROVES it by checking itself against the equations.

-------------------------------------------------------------------------------
WHAT IS BEING MODELLED
-------------------------------------------------------------------------------
We follow ONE biallelic locus: a gene that comes in two versions (alleles),
called A and a. In a diploid population of N individuals there are 2N copies of
the gene (the "gene pool", OpenStax Biology 2e Section 19.1). Let p be the
fraction of those copies that are allele A.

Each generation we build the next generation by reaching into the current gene
pool and drawing 2N copies AT RANDOM (with replacement, weighted by the current
frequencies). That random draw -- formally a Binomial(2N, p) sample -- is
literally GENETIC DRIFT: even with no selection, chance alone makes p wobble up
and down, and eventually it hits 0 (allele A is LOST) or 1 (allele A is FIXED).

Three forces can act before the draw:
  * SELECTION (coefficient s): allele A has relative fitness 1+s, allele a has 1.
    Expected frequency after selection is p' = p(1+s) / (1 + s*p). With s>0,
    A is favoured and drifts upward on average.
  * MUTATION (rates u, v): a fraction u of A copies mutate to a (forward), and a
    fraction v of a copies mutate back to A. Default 0.
  * DRIFT: the Binomial sampling itself, always present whenever N is finite.

-------------------------------------------------------------------------------
THE ROLE OF N  -  WHY THIS IS "DEFINITIVE" FOR POPULATION GENETICS
-------------------------------------------------------------------------------
N is the dial that controls how strong drift is.

  * SMALL N  ->  STRONG DRIFT. Sampling noise is large, heterozygosity bleeds
    away fast, and populations rush to fixation or loss. This is precisely why
    "small populations are more susceptible to genetic drift" (OpenStax Biology
    2e Section 19.2): a bottleneck or founder event can fix or erase an allele
    by pure luck, regardless of fitness.

  * N -> INFINITY  ->  NO DRIFT. The Binomial sample converges on its expected
    value, p stops wobbling, and (with s=u=v=0) allele frequencies do not change
    at all from generation to generation. That non-changing limit IS the
    Hardy-Weinberg equilibrium (OpenStax Biology 2e Section 19.1): the null
    hypothesis of evolution. Hardy-Weinberg is just the Wright-Fisher model with
    the randomness turned off.

So a SINGLE model spans the whole conceptual range -- from the deterministic
Hardy-Weinberg "nothing is happening" baseline to the strong-drift small-
population regime -- and every prediction it makes has a closed-form formula we
can check. That is what makes it the canonical, definitive model of the field.

-------------------------------------------------------------------------------
WHY YOU CAN TRUST THIS CODE  (SELF-VALIDATION)
-------------------------------------------------------------------------------
Before drawing anything, this script runs three independent experiments and
compares the simulation to textbook theory, printing PASS/FAIL for each:

  1. NEUTRAL FIXATION PROBABILITY. With no selection, an allele's chance of
     eventually fixing equals its current frequency p0. Fraction of replicates
     that fix A must be approximately p0.

  2. NEUTRAL HETEROZYGOSITY DECAY. Expected heterozygosity H = 2p(1-p) decays
     geometrically: H(t) = H0 * (1 - 1/(2N))^t. The observed mean must track it.

  3. SELECTION vs KIMURA'S DIFFUSION FORMULA. With s>0 the fixation probability
     of an allele at frequency p0 is
            P_fix = (1 - exp(-4*N*s*p0)) / (1 - exp(-4*N*s)).
     The observed fixation fraction must match this prediction.

If any check fails the script says so loudly. If they all PASS, you are looking
at a faithful implementation of population-genetics theory, not a toy.

Run headless (no window):   set MPLBACKEND=Agg  then  python wright_fisher.py
Run normally (shows plot):  python wright_fisher.py

-------------------------------------------------------------------------------
REFERENCES  (full bibliography in REFERENCES.bib / docs/REFERENCES.md)
-------------------------------------------------------------------------------
  * Hardy, G.H. (1908). Mendelian proportions in a mixed population. Science
    28(706), 49-50.  -> the Hardy-Weinberg null.
  * Wright, S. (1931). Evolution in Mendelian populations. Genetics 16(2),
    97-159.  -> drift in finite populations.
  * Kimura, M. (1962). On the probability of fixation of mutant genes in a
    population. Genetics 47(6), 713-719.  -> the selection fixation formula.
  * Gillespie, J.H. (2004). Population Genetics: A Concise Guide (2nd ed.).
Maps to OpenStax Biology 2e Sections 19.1-19.2.
"""

import numpy as np
import matplotlib.pyplot as plt

# =============================================================================
# PARAMETERS  (tweak these -- the model re-derives everything from them)
# =============================================================================
N    = 100      # number of DIPLOID individuals -> 2N = 200 gene copies in the pool
p0   = 0.5      # starting frequency of allele A (0..1)
s    = 0.02     # selection coefficient: allele A fitness = 1+s, allele a = 1
u    = 0.0      # forward mutation rate A -> a  (per copy per generation)
v    = 0.0      # back   mutation rate a -> A  (per copy per generation)
R    = 500      # number of independent replicate populations to run in parallel
T    = 300      # number of generations to simulate
SEED = 12345    # master random seed for the DISPLAY run (validation uses its own)


# =============================================================================
# CORE ENGINE
# =============================================================================
def selection_then_mutation(p, s, u, v):
    """Deterministic part: expected allele-A frequency AFTER selection and
    mutation, BEFORE the random binomial draw (=drift)."""
    # Genic / additive selection: A has relative fitness 1+s, a has 1.
    p_sel = p * (1.0 + s) / (1.0 + s * p)
    # Mutation: lose fraction u of A, gain fraction v of (1-p).
    p_mut = p_sel * (1.0 - u) + (1.0 - p_sel) * v
    return np.clip(p_mut, 0.0, 1.0)


def run_wright_fisher(N, p0, s, u, v, R, T, rng):
    """Run R replicate Wright-Fisher populations for T generations.

    Returns freqs: array shape (T+1, R) of allele-A frequency p over time.
    Each generation: deterministic selection+mutation, then Binomial(2N, p')
    sampling -- the binomial draw IS genetic drift.
    """
    two_n = 2 * N
    freqs = np.empty((T + 1, R), dtype=float)
    freqs[0, :] = p0
    p = np.full(R, float(p0))
    for t in range(1, T + 1):
        p_prime = selection_then_mutation(p, s, u, v)
        counts = rng.binomial(two_n, p_prime)   # vectorised across all R replicates
        p = counts / two_n
        freqs[t, :] = p
    return freqs


# =============================================================================
# THEORY  (closed-form predictions we validate against)
# =============================================================================
def neutral_H(H0, N, t):
    """Expected heterozygosity after t generations under pure drift:
    H(t) = H0 * (1 - 1/(2N))^t."""
    return H0 * (1.0 - 1.0 / (2.0 * N)) ** t


def kimura_fixation_prob(N, s, p0):
    """Kimura's diffusion approximation for the probability that an allele at
    frequency p0 eventually fixes, given selection coefficient s in a diploid
    population of size N:
        P_fix = (1 - exp(-4 N s p0)) / (1 - exp(-4 N s))
    Reduces to p0 in the neutral limit s -> 0."""
    if abs(s) < 1e-12:
        return p0
    return (1.0 - np.exp(-4.0 * N * s * p0)) / (1.0 - np.exp(-4.0 * N * s))


# --- Mutation-selection balance & dominance (deterministic, infinite-N) -------
# These describe the equilibrium frequency of a DELETERIOUS allele maintained by
# recurrent mutation against selection. They are deterministic predictions
# (Haldane 1927; Crow & Kimura 1970), so we validate them by iterating the
# infinite-population recursion to equilibrium -- no drift involved.

def selection_then_mutation_diploid(q, s, h, u):
    """One generation for a deleterious allele a at frequency q under diploid
    selection with dominance h, plus one-way mutation A->a at rate u.
    Genotype fitnesses: w_AA=1, w_Aa=1-h*s, w_aa=1-s."""
    p = 1.0 - q
    w_Aa, w_aa = 1.0 - h * s, 1.0 - s
    wbar = p * p + 2.0 * p * q * w_Aa + q * q * w_aa
    q_sel = (p * q * w_Aa + q * q * w_aa) / wbar     # freq of a after selection
    q_mut = q_sel + u * (1.0 - q_sel)                # mutation A->a
    return min(max(q_mut, 0.0), 1.0)


def iterate_to_equilibrium(step, x0, tol=1e-13, max_iter=2_000_000):
    """Iterate x <- step(x) until it stops moving; return the fixed point."""
    x = x0
    for _ in range(max_iter):
        x2 = step(x)
        if abs(x2 - x) < tol:
            return x2
        x = x2
    return x


def ms_balance_genic(u, s):
    """Equilibrium deleterious-allele frequency, genic/additive: q_hat = u/s."""
    return u / s


def ms_balance_recessive(u, s):
    """Equilibrium frequency of a fully RECESSIVE deleterious allele: sqrt(u/s)."""
    return np.sqrt(u / s)


def classify(freqs):
    """Given freqs (T+1, R), classify the FINAL state of each replicate."""
    final = freqs[-1, :]
    fixed = int(np.sum(final >= 1.0))          # allele A fixed
    lost = int(np.sum(final <= 0.0))           # allele A lost
    segregating = freqs.shape[1] - fixed - lost
    return fixed, lost, segregating


# =============================================================================
# SELF-VALIDATION  (printed BEFORE any plotting)
# =============================================================================
def run_validation():
    print("=" * 70)
    print(" WRIGHT-FISHER SELF-VALIDATION  (simulation vs closed-form theory)")
    print("=" * 70)

    all_pass = True

    # --- Test 1: neutral fixation probability == p0 -------------------------
    rng1 = np.random.default_rng(2024_0001)
    N1, p0_1, R1, T1 = 50, 0.5, 2000, 4000
    f1 = run_wright_fisher(N1, p0_1, s=0.0, u=0.0, v=0.0, R=R1, T=T1, rng=rng1)
    fixed1, lost1, seg1 = classify(f1)
    frac_fixed1 = fixed1 / R1
    tol1 = 0.05
    pass1 = abs(frac_fixed1 - p0_1) < tol1 and seg1 == 0
    all_pass &= pass1
    print()
    print("[1] NEUTRAL FIXATION PROBABILITY  (theory: P_fix = p0)")
    print(f"    params: N={N1}, p0={p0_1}, R={R1}, T={T1}, s=0")
    print(f"    predicted fraction fixing A : {p0_1:.4f}")
    print(f"    observed  fraction fixing A : {frac_fixed1:.4f}  "
          f"({fixed1} fixed, {lost1} lost, {seg1} still segregating)")
    print(f"    tolerance |obs - p0| < {tol1}  ->  diff = {abs(frac_fixed1 - p0_1):.4f}")
    print(f"    RESULT: {'PASS' if pass1 else 'FAIL'}")

    # --- Test 2: neutral heterozygosity decay -------------------------------
    rng2 = np.random.default_rng(2024_0002)
    N2, p0_2, R2, T2 = 100, 0.5, 4000, 120
    f2 = run_wright_fisher(N2, p0_2, s=0.0, u=0.0, v=0.0, R=R2, T=T2, rng=rng2)
    H_obs_series = np.mean(2.0 * f2 * (1.0 - f2), axis=1)
    H0_2 = 2.0 * p0_2 * (1.0 - p0_2)
    check_gens = [10, 30, 60, 90, 120]
    pass2 = True
    print()
    print("[2] NEUTRAL HETEROZYGOSITY DECAY  (theory: H(t) = H0*(1-1/(2N))^t)")
    print(f"    params: N={N2}, p0={p0_2}, R={R2}, T={T2}, s=0,  H0={H0_2:.4f}")
    print(f"    {'gen':>5} {'observed H':>12} {'predicted H':>12} {'rel.err':>10}  result")
    for g in check_gens:
        H_obs = H_obs_series[g]
        H_pred = neutral_H(H0_2, N2, g)
        rel_err = abs(H_obs - H_pred) / H_pred
        ok = rel_err < 0.10
        pass2 &= ok
        print(f"    {g:>5} {H_obs:>12.5f} {H_pred:>12.5f} {rel_err:>9.2%}  "
              f"{'PASS' if ok else 'FAIL'}")
    all_pass &= pass2
    print(f"    RESULT: {'PASS' if pass2 else 'FAIL'}")

    # --- Test 3: selection vs Kimura's diffusion formula --------------------
    # Choose s in a regime where Kimura's P_fix is an INTERMEDIATE value (not a
    # saturated 1.0), so the agreement is a genuine, informative test. Here a
    # rare allele (p0 small) with mild selection: 4Ns is O(1).
    rng3 = np.random.default_rng(2024_0003)
    N3, p0_3, s3, R3, T3 = 100, 0.05, 0.02, 6000, 8000
    f3 = run_wright_fisher(N3, p0_3, s=s3, u=0.0, v=0.0, R=R3, T=T3, rng=rng3)
    fixed3, lost3, seg3 = classify(f3)
    frac_fixed3 = fixed3 / R3
    p_kimura = kimura_fixation_prob(N3, s3, p0_3)
    tol3 = 0.10
    pass3 = (frac_fixed3 > p0_3) and (abs(frac_fixed3 - p_kimura) < tol3) and seg3 == 0
    all_pass &= pass3
    print()
    print("[3] SELECTION FIXATION PROBABILITY  (theory: Kimura diffusion approx.)")
    print(f"    params: N={N3}, p0={p0_3}, s={s3}, R={R3}, T={T3}")
    print(f"    P_fix = (1 - exp(-4Nsp0)) / (1 - exp(-4Ns))")
    print(f"    predicted (Kimura)          : {p_kimura:.4f}")
    print(f"    observed  fraction fixing A : {frac_fixed3:.4f}  "
          f"({fixed3} fixed, {lost3} lost, {seg3} still segregating)")
    print(f"    sanity: observed ({frac_fixed3:.4f}) > p0 ({p0_3})?  "
          f"{'yes' if frac_fixed3 > p0_3 else 'NO'}")
    print(f"    tolerance |obs - Kimura| < {tol3}  ->  diff = {abs(frac_fixed3 - p_kimura):.4f}")
    print(f"    RESULT: {'PASS' if pass3 else 'FAIL'}")

    # --- Test 4: mutation-selection balance (genic) -------------------------
    # A deleterious allele a (A has fitness 1+s, so selection ~s against a) fed
    # by one-way mutation A->a at rate u settles at q_hat = u/s. This is the
    # leading-order (small-s) result; the exact fixed point of this recursion is
    # (u/s)(1+s), so we keep s small enough that the O(s) correction is < 1%.
    u4, s4 = 1e-4, 0.01
    p_eq = iterate_to_equilibrium(lambda p: float(selection_then_mutation(p, s4, u4, 0.0)),
                                  0.999)
    q_eq = 1.0 - p_eq
    q_pred4 = ms_balance_genic(u4, s4)
    pass4 = abs(q_eq - q_pred4) / q_pred4 < 0.03
    all_pass &= pass4
    print()
    print("[4] MUTATION-SELECTION BALANCE, genic  (theory: q_hat = u/s)")
    print(f"    params: s={s4}, u={u4} (v=0)")
    print(f"    predicted q_hat = u/s = {q_pred4:.5f}   observed = {q_eq:.5f}")
    print(f"    RESULT: {'PASS' if pass4 else 'FAIL'}")

    # --- Test 5: dominance changes the balance ------------------------------
    # Diploid selection w_AA=1, w_Aa=1-h*s, w_aa=1-s. A recessive deleterious
    # allele (h=0) hides in heterozygotes -> q_hat = sqrt(u/s), far higher than
    # the additive case (h=0.5 -> q_hat ~ u/(h*s) = 2u/s).
    u5, s5 = 1e-4, 0.02
    q_rec = iterate_to_equilibrium(lambda q: selection_then_mutation_diploid(q, s5, 0.0, u5),
                                   0.01)
    q_add = iterate_to_equilibrium(lambda q: selection_then_mutation_diploid(q, s5, 0.5, u5),
                                   0.01)
    pred_rec = ms_balance_recessive(u5, s5)            # sqrt(u/s)
    pred_add = u5 / (0.5 * s5)                          # u/(h s)
    pass5 = (abs(q_rec - pred_rec) / pred_rec < 0.05 and
             abs(q_add - pred_add) / pred_add < 0.05 and q_rec > 5.0 * q_add)
    all_pass &= pass5
    print()
    print("[5] DOMINANCE & MUTATION-SELECTION BALANCE  (recessive hides from selection)")
    print(f"    params: s={s5}, u={u5}")
    print(f"    recessive (h=0): predicted sqrt(u/s)={pred_rec:.5f}  observed={q_rec:.5f}")
    print(f"    additive  (h=0.5): predicted u/(h*s)={pred_add:.5f}  observed={q_add:.5f}")
    print(f"    recessive allele >5x commoner than additive?  "
          f"{'yes' if q_rec > 5.0 * q_add else 'NO'}")
    print(f"    RESULT: {'PASS' if pass5 else 'FAIL'}")

    print()
    print("-" * 70)
    print(f" OVERALL: {'ALL VALIDATIONS PASSED' if all_pass else 'SOME VALIDATIONS FAILED'}")
    print("=" * 70)
    print()
    return all_pass


# =============================================================================
# VISUALISATION  (the display run -- numbers AND pictures)
# =============================================================================
def make_figure(freqs, N, p0, s, u, v):
    T = freqs.shape[0] - 1
    R = freqs.shape[1]
    gens = np.arange(T + 1)

    mean_p = np.mean(freqs, axis=1)
    H_obs = np.mean(2.0 * freqs * (1.0 - freqs), axis=1)
    H0 = 2.0 * p0 * (1.0 - p0)
    H_pred = neutral_H(H0, N, gens)
    fixed, lost, segregating = classify(freqs)

    fig = plt.figure(figsize=(14, 9))
    fig.suptitle("The Wright-Fisher Model  -  genetic drift + selection + mutation, "
                 "checked against theory", fontsize=14, fontweight="bold")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.3, 1.0], hspace=0.32, wspace=0.24)

    # --- Panel 1: spaghetti plot of every replicate ------------------------
    ax1 = fig.add_subplot(gs[0, :])
    n_show = min(R, 500)
    for r in range(n_show):
        ax1.plot(gens, freqs[:, r], color="steelblue", alpha=0.06, linewidth=0.8)
    ax1.plot(gens, mean_p, color="black", linewidth=2.2, label="mean p across replicates")
    ax1.axhline(0.0, color="firebrick", linestyle=":", linewidth=1, label="loss (p=0)")
    ax1.axhline(1.0, color="green", linestyle=":", linewidth=1, label="fixation (p=1)")
    ax1.set_xlim(0, T)
    ax1.set_ylim(-0.02, 1.02)
    ax1.set_xlabel("generation")
    ax1.set_ylabel("allele-A frequency  p")
    ax1.set_title(f"Panel 1: {R} replicate populations drifting to fixation or loss  "
                  f"(N={N}, s={s})")
    ax1.legend(loc="center right", fontsize=8)

    # --- Panel 2: heterozygosity vs neutral theory -------------------------
    ax2 = fig.add_subplot(gs[1, 0])
    ax2.plot(gens, H_obs, color="darkorange", linewidth=2.0,
             label="observed mean H = mean[2p(1-p)]")
    ax2.plot(gens, H_pred, color="navy", linestyle="--", linewidth=1.8,
             label=r"neutral theory $H_0(1-\frac{1}{2N})^t$")
    ax2.set_xlim(0, T)
    ax2.set_ylim(0, max(H0 * 1.05, H_obs.max() * 1.05, 0.01))
    ax2.set_xlabel("generation")
    ax2.set_ylabel("heterozygosity  H")
    note = "(overlap is exact when s=0; selection makes observed decay faster)"
    ax2.set_title("Panel 2: heterozygosity decay vs theory\n" + note, fontsize=9)
    ax2.legend(loc="upper right", fontsize=8)

    # --- Panel 3: fate of replicates + live numbers ------------------------
    ax3 = fig.add_subplot(gs[1, 1])
    cats = ["fixed A\n(p=1)", "lost A\n(p=0)", "still\nsegregating"]
    vals = [fixed, lost, segregating]
    colors = ["green", "firebrick", "goldenrod"]
    bars = ax3.bar(cats, vals, color=colors, alpha=0.8, edgecolor="black")
    for b, val in zip(bars, vals):
        ax3.text(b.get_x() + b.get_width() / 2, b.get_height() + R * 0.01,
                 f"{val}\n({val / R:.1%})", ha="center", va="bottom", fontsize=9)
    ax3.set_ylim(0, R * 1.18)
    ax3.set_ylabel("number of replicates")
    ax3.set_title(f"Panel 3: fate after {T} generations  (R={R})", fontsize=10)

    p_kimura = kimura_fixation_prob(N, s, p0)
    live = (
        "LIVE NUMBERS\n"
        f"generation reached : {T}\n"
        f"N (diploids)       : {N}   (2N copies = {2 * N})\n"
        f"s (selection)      : {s}\n"
        f"u, v (mutation)    : {u}, {v}\n"
        f"start p0           : {p0}\n"
        f"mean p (final)     : {mean_p[-1]:.4f}\n"
        f"fraction fixed A   : {fixed / R:.4f}\n"
        f"Kimura P_fix       : {p_kimura:.4f}\n"
        f"H observed (final) : {H_obs[-1]:.4f}\n"
        f"H neutral-theory   : {H_pred[-1]:.4f}"
    )
    ax3.text(1.04, 1.0, live, transform=ax3.transAxes, va="top", ha="left",
             fontsize=8.5, family="monospace",
             bbox=dict(boxstyle="round", facecolor="whitesmoke", edgecolor="gray"))

    fig.subplots_adjust(right=0.80, top=0.92, bottom=0.07, left=0.06)
    return fig


# =============================================================================
# MAIN
# =============================================================================
if __name__ == "__main__":
    # 1) Validate the engine against theory (independent RNG/params).
    run_validation()

    # 2) Display run with the parameters at the top of the file.
    rng = np.random.default_rng(SEED)
    freqs = run_wright_fisher(N, p0, s, u, v, R, T, rng)

    fixed, lost, segregating = classify(freqs)
    mean_p = np.mean(freqs, axis=1)
    print(" DISPLAY RUN SUMMARY")
    print("-" * 70)
    print(f"   N={N}  p0={p0}  s={s}  u={u}  v={v}  R={R}  T={T}  SEED={SEED}")
    print(f"   final mean p     : {mean_p[-1]:.4f}")
    print(f"   replicates fixed : {fixed} ({fixed / R:.1%})")
    print(f"   replicates lost  : {lost} ({lost / R:.1%})")
    print(f"   still segregating: {segregating} ({segregating / R:.1%})")
    print(f"   Kimura P_fix      : {kimura_fixation_prob(N, s, p0):.4f}")
    print("-" * 70)

    make_figure(freqs, N, p0, s, u, v)
    plt.show()
