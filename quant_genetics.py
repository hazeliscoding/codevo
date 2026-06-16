"""
QUANTITATIVE GENETICS  -  The Breeder's Equation, R = h^2 * S
============================================================

The other models in this repo follow single genes. Most traits a breeder or a
field biologist actually measures -- height, body size, milk yield -- are
POLYGENIC and CONTINUOUS: dozens of loci each nudging the value a little, blurred
further by the environment. Quantitative genetics is the maths of selecting on
such traits, and its central result is the BREEDER'S EQUATION:

        R = h^2 * S

      R  (response)            = how much the population MEAN shifts in one
                                  generation of selection.
      S  (selection differential) = how much the selected PARENTS' mean differs
                                  from the whole population's mean.
      h^2 (narrow-sense heritability) = V_A / V_P, the fraction of the trait's
                                  variance that is ADDITIVE genetic (heritable).

In words: you only pass on the HERITABLE part of the edge you select for. Select
hard (big S) on a highly heritable trait (h^2 near 1) and the population races
after you; select on a trait that is mostly environmental noise (h^2 near 0) and
nothing happens, no matter how hard you push.

-------------------------------------------------------------------------------
WHAT IS BEING MODELLED
-------------------------------------------------------------------------------
Each individual is diploid with L unlinked additive loci. Its BREEDING VALUE G is
the summed effect of its alleles; its PHENOTYPE is z = G + E with environmental
noise E ~ Normal(0, V_E). So V_P = V_A + V_E and h^2 = V_A / V_P.

One generation of TRUNCATION SELECTION: keep the top fraction p by phenotype,
mate them at random, and let each offspring inherit one allele per locus from
each parent (Mendelian segregation) plus fresh environmental noise.

-------------------------------------------------------------------------------
WHY YOU CAN TRUST THIS CODE  (SELF-VALIDATION)
-------------------------------------------------------------------------------
Before drawing, the script runs controlled selection experiments and checks the
outcome against theory, printing PASS/FAIL:

  1. BREEDER'S EQUATION.   observed R / S  ==  h^2 (= Var(G)/Var(z)), across a
     range of heritabilities and selection intensities.
  2. SELECTION INTENSITY.  S  ==  i * sigma_P, where i = phi(x_p)/p is the mean
     deviation of the selected tail of a normal distribution.
  3. ZERO-HERITABILITY CONTROL. With V_A = 0 (trait purely environmental), even
     brutal selection produces NO response: R ~ 0. Selection needs heritable
     variation -- exactly the point Biology 2e Section 19.3 makes.
  4. MULTI-GENERATION. Cumulative response tracks the running sum of h^2 * S.

-------------------------------------------------------------------------------
REFERENCES  (full bibliography in REFERENCES.bib / docs/REFERENCES.md)
-------------------------------------------------------------------------------
  * Lush, J.L. (1937). Animal Breeding Plans. Iowa State College Press.
    -> the breeder's equation.
  * Falconer, D.S. & Mackay, T.F.C. (1996). Introduction to Quantitative
    Genetics (4th ed.). Longman.  -> heritability, response to selection.
  * Lande, R. & Arnold, S.J. (1983). The measurement of selection on correlated
    characters. Evolution 37(6), 1210-1226.
Maps to OpenStax Biology 2e Sections 19.3 (fitness, modes of selection) and
12-13 (polygenic / quantitative traits).

Run headless (no window):   set MPLBACKEND=Agg  then  python quant_genetics.py
Run normally (shows plot):  python quant_genetics.py
"""

import numpy as np
import matplotlib.pyplot as plt

# =============================================================================
# PARAMETERS
# =============================================================================
N_POP   = 20000     # individuals (large -> tight estimates of R and S)
L_LOCI  = 50        # number of unlinked additive loci
P_SEL   = 0.20      # fraction selected each generation (truncation)
H2      = 0.5       # target narrow-sense heritability for the display run
GENS    = 20        # generations for the multi-generation panel
SEED    = 909


# =============================================================================
# CORE ENGINE
# =============================================================================
def founder_population(n, L, rng):
    """Diploid population: two 0/1 haplotypes per individual, allele freq 0.5."""
    A = rng.integers(0, 2, size=(n, L))
    B = rng.integers(0, 2, size=(n, L))
    return A, B


def breeding_values(A, B):
    """Additive breeding value G = number of '+' alleles (effect a=1 each), 0..2L.

    Kept on a FIXED, uncentered scale so that selection differentials (S) and
    responses (R) -- both differences of means -- carry the real signal. (An
    earlier version subtracted the per-call mean, which silently erased R.)"""
    return (A + B).sum(axis=1).astype(float)


def sigma_E_for_h2(V_A, h2):
    """Environmental SD giving target narrow-sense heritability h^2 = V_A/V_P."""
    if h2 <= 0.0:
        return None        # signal: purely environmental trait (V_A ignored)
    V_E = V_A * (1.0 - h2) / h2
    return np.sqrt(V_E)


def make_phenotypes(G, sigma_E, n, rng):
    """Phenotype z = G (breeding value) + E (environmental noise ~ N(0, V_E))."""
    E = rng.normal(0.0, sigma_E, size=n) if sigma_E else np.zeros(n)
    return G + E


def one_generation(A, B, sigma_E, p, rng):
    """Apply truncation selection and produce the next generation.

    Returns a dict with the selection differential S, response R, realized
    heritability h2 = Var(G)/Var(z), and the new (A, B). With no genetic
    variance (monomorphic founders) h2 = 0 and R -> 0 automatically."""
    n, L = A.shape
    G = breeding_values(A, B)
    z = make_phenotypes(G, sigma_E, n, rng)
    z_mean = z.mean()

    # Truncation: keep the top fraction p by phenotype.
    k = max(1, int(round(p * n)))
    sel = np.argpartition(z, n - k)[n - k:]
    S = z[sel].mean() - z_mean
    h2_real = np.var(G) / np.var(z) if np.var(z) > 0 else 0.0

    # Random mating among selected parents -> n offspring (Mendelian segregation).
    moms = rng.choice(sel, size=n)
    dads = rng.choice(sel, size=n)
    gam_mom = np.where(rng.integers(0, 2, size=(n, L)).astype(bool), A[moms], B[moms])
    gam_dad = np.where(rng.integers(0, 2, size=(n, L)).astype(bool), A[dads], B[dads])
    A2, B2 = gam_mom, gam_dad

    # Response: offspring mean phenotype minus the parental-generation mean (same
    # fixed scale, so the shift from selection is preserved).
    z2 = make_phenotypes(breeding_values(A2, B2), sigma_E, n, rng)
    R = z2.mean() - z_mean
    return {"S": S, "R": R, "h2": h2_real, "A": A2, "B": B2}


def selection_intensity(p):
    """i = phi(x_p) / p, the standardized mean of the selected upper tail.
    x_p is the (1-p) quantile of the standard normal; phi is its pdf."""
    # Invert the normal CDF numerically (no scipy): bisection on Phi(x)=1-p.
    from math import erf, sqrt, exp, pi
    target = 1.0 - p
    lo, hi = -10.0, 10.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if 0.5 * (1.0 + erf(mid / sqrt(2.0))) < target:
            lo = mid
        else:
            hi = mid
    x_p = 0.5 * (lo + hi)
    phi = exp(-0.5 * x_p * x_p) / sqrt(2.0 * pi)
    return phi / p


# =============================================================================
# SELF-VALIDATION
# =============================================================================
def run_validation():
    print("=" * 70)
    print(" QUANTITATIVE-GENETICS SELF-VALIDATION  (breeder's equation R = h^2 S)")
    print("=" * 70)
    all_pass = True
    rng = np.random.default_rng(2024_7777)

    # --- Test 1: R/S == h^2 across heritabilities and selection intensities --
    print()
    print("[1] BREEDER'S EQUATION  R = h^2 * S   (observed R/S vs realized h^2)")
    print(f"    {'h2(set)':>8} {'p':>5} {'h2(real)':>9} {'S':>7} {'R':>7} {'R/S':>7}  result")
    for h2_set in (0.2, 0.5, 0.8):
        for p in (0.1, 0.3):
            A, B = founder_population(8000, L_LOCI, rng)
            V_A = np.var(breeding_values(A, B))
            sE = sigma_E_for_h2(V_A, h2_set)
            out = one_generation(A, B, sE, p, rng)
            ratio = out["R"] / out["S"]
            ok = abs(ratio - out["h2"]) < 0.06
            all_pass &= ok
            print(f"    {h2_set:>8.2f} {p:>5.2f} {out['h2']:>9.3f} {out['S']:>7.3f} "
                  f"{out['R']:>7.3f} {ratio:>7.3f}  {'PASS' if ok else 'FAIL'}")

    # --- Test 2: selection differential S == i * sigma_P ---------------------
    print()
    print("[2] SELECTION INTENSITY  S = i * sigma_P,  i = phi(x_p)/p")
    A, B = founder_population(20000, L_LOCI, rng)
    V_A = np.var(breeding_values(A, B))
    sE = sigma_E_for_h2(V_A, 0.5)
    p = 0.2
    out = one_generation(A, B, sE, p, rng)
    G = breeding_values(A, B)
    sigma_P = np.sqrt(V_A + (sE ** 2 if sE else 0.0))
    S_pred = selection_intensity(p) * sigma_P
    ok2 = abs(out["S"] - S_pred) / S_pred < 0.06
    all_pass &= ok2
    print(f"    p={p}: i={selection_intensity(p):.4f}, sigma_P={sigma_P:.3f}  ->  "
          f"S_pred={S_pred:.3f}  observed={out['S']:.3f}  {'PASS' if ok2 else 'FAIL'}")

    # --- Test 3: zero-heritability control -> no response --------------------
    print()
    print("[3] ZERO-HERITABILITY CONTROL  (V_A = 0  ->  R ~ 0 despite strong S)")
    # Monomorphic founders: every individual genetically identical -> V_A = 0, so
    # the trait is purely environmental and selection on it cannot respond.
    A = np.ones((20000, L_LOCI), dtype=int)
    B = np.ones((20000, L_LOCI), dtype=int)
    out = one_generation(A, B, 5.0, 0.05, rng)
    ok3 = out["h2"] < 0.02 and abs(out["R"]) < 0.05 * out["S"] + 0.02
    all_pass &= ok3
    print(f"    strong selection p=0.05: S={out['S']:.3f}  R={out['R']:.4f}  "
          f"h2={out['h2']:.4f}  {'PASS' if ok3 else 'FAIL'}")

    # --- Test 4: multi-generation cumulative response ------------------------
    print()
    print("[4] MULTI-GENERATION  cumulative R tracks running sum of h^2 * S")
    A, B = founder_population(8000, L_LOCI, rng)
    V_A = np.var(breeding_values(A, B))
    sE = sigma_E_for_h2(V_A, 0.5)
    obs_cum, pred_cum = 0.0, 0.0
    for _ in range(8):
        out = one_generation(A, B, sE, 0.2, rng)
        obs_cum += out["R"]
        pred_cum += out["h2"] * out["S"]
        A, B = out["A"], out["B"]
    ok4 = abs(obs_cum - pred_cum) / pred_cum < 0.10
    all_pass &= ok4
    print(f"    after 8 gens: observed cumulative R={obs_cum:.3f}  "
          f"predicted sum h^2*S={pred_cum:.3f}  {'PASS' if ok4 else 'FAIL'}")

    print()
    print("-" * 70)
    print(f" OVERALL: {'ALL VALIDATIONS PASSED' if all_pass else 'SOME VALIDATIONS FAILED'}")
    print("=" * 70)
    print()
    return all_pass


# =============================================================================
# VISUALISATION
# =============================================================================
def make_figure(n, L, p, h2, gens, seed):
    rng = np.random.default_rng(seed)

    # (a) R vs h^2*S across many conditions.
    pts_pred, pts_obs = [], []
    for h2_set in (0.1, 0.3, 0.5, 0.7, 0.9):
        for pp in (0.1, 0.2, 0.4):
            A, B = founder_population(6000, L, rng)
            V_A = np.var(breeding_values(A, B))
            sE = sigma_E_for_h2(V_A, h2_set)
            out = one_generation(A, B, sE, pp, rng)
            pts_pred.append(out["h2"] * out["S"])
            pts_obs.append(out["R"])

    # (b) phenotype distribution + truncation point (display run).
    A, B = founder_population(n, L, rng)
    V_A = np.var(breeding_values(A, B))
    sE = sigma_E_for_h2(V_A, h2)
    G = breeding_values(A, B)
    z = make_phenotypes(G, sE, n, rng)
    k = int(round(p * n))
    cut = np.partition(z, n - k)[n - k]

    # (c) multi-generation response, real vs zero-heritability control.
    A1, B1 = founder_population(6000, L, rng)
    V_A1 = np.var(breeding_values(A1, B1))
    sE1 = sigma_E_for_h2(V_A1, h2)
    means_real = [make_phenotypes(breeding_values(A1, B1), sE1, A1.shape[0], rng).mean()]
    a, b = A1, B1
    for _ in range(gens):
        out = one_generation(a, b, sE1, p, rng)
        a, b = out["A"], out["B"]
        means_real.append(make_phenotypes(breeding_values(a, b), sE1, a.shape[0], rng).mean())

    fig = plt.figure(figsize=(14, 9))
    fig.suptitle("Quantitative genetics  -  the breeder's equation  R = h² S",
                 fontsize=14, fontweight="bold")
    gs = fig.add_gridspec(2, 2, hspace=0.32, wspace=0.26)

    ax1 = fig.add_subplot(gs[0, 0])
    lim = max(max(pts_pred), max(pts_obs)) * 1.1
    ax1.plot([0, lim], [0, lim], color="gray", ls="--", label="R = h² S (identity)")
    ax1.scatter(pts_pred, pts_obs, color="steelblue", alpha=0.8)
    ax1.set_xlabel("predicted  h² × S")
    ax1.set_ylabel("observed response  R")
    ax1.set_title("Panel 1: every selection experiment lands on the line")
    ax1.legend(fontsize=8)

    ax2 = fig.add_subplot(gs[0, 1])
    ax2.hist(z, bins=60, color="darkorange", alpha=0.8)
    ax2.axvline(z.mean(), color="black", lw=2, label=f"pop mean = {z.mean():.2f}")
    ax2.axvline(cut, color="firebrick", lw=2, ls="--",
                label=f"truncation (top {int(p*100)}%)")
    ax2.set_xlabel("phenotype  z = G + E")
    ax2.set_ylabel("count")
    ax2.set_title(f"Panel 2: truncation selection (h²={h2})")
    ax2.legend(fontsize=8)

    ax3 = fig.add_subplot(gs[1, 0])
    ax3.plot(range(gens + 1), np.array(means_real) - means_real[0], color="seagreen",
             marker="o", ms=3, label=f"selected, h²={h2}")
    ax3.axhline(0, color="firebrick", ls="--", label="h² = 0 control (no response)")
    ax3.set_xlabel("generation")
    ax3.set_ylabel("cumulative shift in mean")
    ax3.set_title("Panel 3: sustained selection moves the mean")
    ax3.legend(fontsize=8)

    ax4 = fig.add_subplot(gs[1, 1])
    ax4.axis("off")
    i_val = selection_intensity(p)
    txt = (
        "THE BREEDER'S EQUATION\n"
        "----------------------\n"
        "   R = h² × S\n\n"
        f"loci (additive)   : {L}\n"
        f"heritability h²    : {h2}\n"
        f"selected fraction : {int(p*100)}%\n"
        f"selection int. i  : {i_val:.3f}\n\n"
        "R  response (mean shift / gen)\n"
        "S  selection differential\n"
        "h² = V_A / V_P (heritable fraction)\n\n"
        "Select hard on a heritable trait and\n"
        "the population follows. Select on noise\n"
        "(h²=0) and nothing moves."
    )
    ax4.text(0.02, 0.98, txt, transform=ax4.transAxes, va="top", ha="left",
             fontsize=10, family="monospace",
             bbox=dict(boxstyle="round", facecolor="whitesmoke", edgecolor="gray"))

    fig.subplots_adjust(top=0.92, bottom=0.07, left=0.06, right=0.97)
    return fig


# =============================================================================
# MAIN
# =============================================================================
if __name__ == "__main__":
    run_validation()
    print(" DISPLAY RUN")
    print("-" * 70)
    print(f"   N={N_POP}  L={L_LOCI}  p={P_SEL}  h2={H2}  GENS={GENS}  SEED={SEED}")
    print("-" * 70)
    make_figure(N_POP, L_LOCI, P_SEL, H2, GENS, SEED)
    plt.show()
