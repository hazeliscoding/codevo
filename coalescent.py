"""
THE COALESCENT  -  Genealogy Read Backwards in Time
===================================================

Wright-Fisher (see wright_fisher.py) runs evolution FORWARD: start with a gene
pool, draw the next generation, watch alleles drift. The COALESCENT runs the
same process BACKWARD: take a sample of n gene copies ALIVE TODAY and trace
their family lines up the page until they all meet at a single common ancestor.
It is the exact mathematical mirror of the forward model -- and the natural
analytic twin of the family-tree / lineage tracker in evolution_ecosystem.py.

-------------------------------------------------------------------------------
WHAT IS BEING MODELLED
-------------------------------------------------------------------------------
Sample n gene copies from a large population of effective size N. Look backward:
each pair of lineages, every generation, has a 1/N chance of sharing a parent
(coalescing). With k lineages currently present there are C(k,2)=k(k-1)/2 pairs,
so the chance SOME pair coalesces in a given generation is about C(k,2)/N.

Rescale time in units of N generations and that becomes Kingman's coalescent
(Kingman 1982): while there are k lineages, the waiting time until the next
coalescence is EXPONENTIAL with rate C(k,2). We draw those waiting times,
merge a random pair each time, and stop when a single lineage remains -- the
Most Recent Common Ancestor (MRCA).

Two quantities summarise a tree:
  * T_MRCA   -- total height: how far back the whole sample's ancestor lies.
  * L (total branch length) -- the summed length of every branch; mutations
    fall on the tree in proportion to L, so L controls genetic diversity.

Add mutations at scaled rate theta = 2*N*u along the branches (infinite-sites
model) and the number of SEGREGATING SITES S follows Watterson (1975).

-------------------------------------------------------------------------------
WHY YOU CAN TRUST THIS CODE  (SELF-VALIDATION)
-------------------------------------------------------------------------------
Before drawing, the script simulates many independent genealogies and checks
the sample means against the closed-form expectations, printing PASS/FAIL:

  1. T_MRCA.   E[T_MRCA] = 2 * (1 - 1/n)           (units of N generations)
  2. TREE LEN. E[L]      = 2 * H(n-1),  H(m)=sum_{i=1..m} 1/i  (harmonic number)
  3. SEG SITES E[S]      = theta * H(n-1)           (Watterson 1975)

Note E[T_MRCA] -> 2 as n -> infinity: adding samples barely raises the root,
but each one adds a short twig, so E[L] keeps growing like ln(n). That is the
coalescent's signature, and both fall straight out of the formulas above.

Run headless (no window):   set MPLBACKEND=Agg  then  python coalescent.py
Run normally (shows plot):  python coalescent.py

-------------------------------------------------------------------------------
REFERENCES  (full bibliography in REFERENCES.bib / docs/REFERENCES.md)
-------------------------------------------------------------------------------
  * Kingman, J.F.C. (1982). The coalescent. Stochastic Processes and their
    Applications 13(3), 235-248.  -> the model itself.
  * Watterson, G.A. (1975). On the number of segregating sites in genetical
    models without recombination. Theoretical Population Biology 7(2), 256-276.
  * Wakeley, J. (2009). Coalescent Theory: An Introduction. Roberts & Co.
Maps to OpenStax Biology 2e Sections 19.1-19.2 (gene pool, drift, common descent).
"""

import numpy as np
import matplotlib.pyplot as plt

# =============================================================================
# PARAMETERS
# =============================================================================
N_SAMPLE = 20       # number of gene copies sampled today (the sample size n)
THETA    = 5.0      # scaled mutation rate theta = 2*N*u (for segregating sites)
R        = 20000    # independent genealogies to simulate
SEED     = 4242     # RNG seed for the display run


# =============================================================================
# CORE ENGINE  -  simulate one Kingman coalescent
# =============================================================================
def simulate_tree(n, rng):
    """Simulate one coalescent genealogy for a sample of n lineages.

    Time is in units of N generations. While k lineages remain, the waiting
    time to the next coalescence is Exponential(rate = k(k-1)/2). Returns
    (t_mrca, total_branch_length).
    """
    t_mrca = 0.0
    total_len = 0.0
    for k in range(n, 1, -1):
        rate = k * (k - 1) / 2.0
        dt = rng.exponential(1.0 / rate)   # time spent with k lineages
        t_mrca += dt
        total_len += k * dt                # k branches each of length dt
    return t_mrca, total_len


def simulate_many(n, R, theta, rng):
    """Run R independent genealogies. Returns arrays (t_mrca, length, seg_sites).

    Segregating sites: under the infinite-sites model, mutations fall on the
    tree as Poisson with mean (theta/2) * L, giving E[S] = theta * H(n-1)."""
    t = np.empty(R)
    L = np.empty(R)
    for r in range(R):
        t[r], L[r] = simulate_tree(n, rng)
    S = rng.poisson((theta / 2.0) * L)
    return t, L, S


# =============================================================================
# THEORY  (closed-form expectations we validate against)
# =============================================================================
def harmonic(m):
    """H(m) = sum_{i=1..m} 1/i."""
    return float(np.sum(1.0 / np.arange(1, m + 1)))


def expected_tmrca(n):
    """E[T_MRCA] = 2 * (1 - 1/n)  (units of N generations)."""
    return 2.0 * (1.0 - 1.0 / n)


def expected_length(n):
    """E[total branch length] = 2 * H(n-1)."""
    return 2.0 * harmonic(n - 1)


def expected_seg_sites(n, theta):
    """E[S] = theta * H(n-1)   (Watterson 1975)."""
    return theta * harmonic(n - 1)


# =============================================================================
# SELF-VALIDATION
# =============================================================================
def run_validation():
    print("=" * 70)
    print(" COALESCENT SELF-VALIDATION  (simulation vs closed-form theory)")
    print("=" * 70)
    all_pass = True
    rng = np.random.default_rng(2024_5151)

    # --- Test 1 & 2: T_MRCA and tree length across several sample sizes -------
    print()
    print("[1+2] T_MRCA and TOTAL TREE LENGTH vs theory")
    print(f"    {'n':>4} {'E[Tmrca]':>9} {'obs':>8} | {'E[L]':>8} {'obs':>8}   result")
    for n in (2, 5, 20, 50):
        t, L, _ = simulate_many(n, 8000, 0.0, rng)
        et, eL = expected_tmrca(n), expected_length(n)
        ot, oL = t.mean(), L.mean()
        ok = abs(ot - et) / et < 0.05 and abs(oL - eL) / eL < 0.05
        all_pass &= ok
        print(f"    {n:>4} {et:>9.4f} {ot:>8.4f} | {eL:>8.4f} {oL:>8.4f}   "
              f"{'PASS' if ok else 'FAIL'}")

    # --- Test 3: segregating sites vs Watterson ------------------------------
    print()
    print("[3] SEGREGATING SITES  E[S] = theta * H(n-1)  (Watterson 1975)")
    n, theta = 30, 8.0
    _, _, S = simulate_many(n, 12000, theta, rng)
    eS, oS = expected_seg_sites(n, theta), S.mean()
    ok3 = abs(oS - eS) / eS < 0.05
    all_pass &= ok3
    print(f"    n={n}, theta={theta}:  predicted E[S]={eS:.3f}  observed={oS:.3f}  "
          f"{'PASS' if ok3 else 'FAIL'}")

    # --- Test 4: T_MRCA saturates while L keeps growing ----------------------
    print()
    print("[4] STRUCTURAL: E[T_MRCA] -> 2 (bounded) but E[L] ~ 2 ln(n) (grows)")
    big = 2000
    ok4 = expected_tmrca(big) < 2.0 and expected_length(big) > expected_length(20)
    all_pass &= ok4
    print(f"    E[Tmrca](n=2000)={expected_tmrca(big):.4f} (<2),  "
          f"E[L](2000)={expected_length(big):.2f} > E[L](20)={expected_length(20):.2f}  "
          f"{'PASS' if ok4 else 'FAIL'}")

    print()
    print("-" * 70)
    print(f" OVERALL: {'ALL VALIDATIONS PASSED' if all_pass else 'SOME VALIDATIONS FAILED'}")
    print("=" * 70)
    print()
    return all_pass


# =============================================================================
# VISUALISATION
# =============================================================================
def make_figure(n, theta, R, seed):
    rng = np.random.default_rng(seed)
    t, L, S = simulate_many(n, R, theta, rng)

    fig = plt.figure(figsize=(14, 9))
    fig.suptitle("The Coalescent  -  genealogy of a sample, read backward in time",
                 fontsize=14, fontweight="bold")
    gs = fig.add_gridspec(2, 2, hspace=0.32, wspace=0.26)

    # Panel 1: distribution of T_MRCA
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.hist(t, bins=60, color="steelblue", alpha=0.8, density=True)
    ax1.axvline(t.mean(), color="black", lw=2, label=f"observed mean = {t.mean():.3f}")
    ax1.axvline(expected_tmrca(n), color="firebrick", ls="--", lw=2,
                label=f"theory 2(1-1/n) = {expected_tmrca(n):.3f}")
    ax1.set_xlabel("T_MRCA  (units of N generations)")
    ax1.set_ylabel("density")
    ax1.set_title(f"Panel 1: time to common ancestor (n={n})")
    ax1.legend(fontsize=8)

    # Panel 2: distribution of total tree length
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.hist(L, bins=60, color="darkorange", alpha=0.8, density=True)
    ax2.axvline(L.mean(), color="black", lw=2, label=f"observed mean = {L.mean():.3f}")
    ax2.axvline(expected_length(n), color="navy", ls="--", lw=2,
                label=f"theory 2*H(n-1) = {expected_length(n):.3f}")
    ax2.set_xlabel("total branch length  (units of N generations)")
    ax2.set_ylabel("density")
    ax2.set_title("Panel 2: total tree length (drives diversity)")
    ax2.legend(fontsize=8)

    # Panel 3: E[T_MRCA] and E[L] vs sample size
    ax3 = fig.add_subplot(gs[1, 0])
    ns = np.arange(2, 101)
    ax3.plot(ns, [expected_tmrca(int(k)) for k in ns], color="firebrick",
             label="E[T_MRCA] = 2(1-1/n)  -> 2")
    ax3.plot(ns, [expected_length(int(k)) for k in ns], color="navy",
             label="E[L] = 2*H(n-1)  ~ 2 ln n")
    ax3.set_xlabel("sample size  n")
    ax3.set_ylabel("expected value  (units of N)")
    ax3.set_title("Panel 3: root saturates, length keeps growing")
    ax3.legend(fontsize=8)

    # Panel 4: segregating sites with Watterson mean + live numbers
    ax4 = fig.add_subplot(gs[1, 1])
    maxS = int(S.max()) if S.max() > 0 else 1
    ax4.hist(S, bins=range(0, maxS + 2), color="seagreen", alpha=0.8, density=True,
             align="left")
    ax4.axvline(S.mean(), color="black", lw=2, label=f"observed mean = {S.mean():.2f}")
    ax4.axvline(expected_seg_sites(n, theta), color="purple", ls="--", lw=2,
                label=f"Watterson theta*H(n-1) = {expected_seg_sites(n, theta):.2f}")
    ax4.set_xlabel("segregating sites  S")
    ax4.set_ylabel("density")
    ax4.set_title(f"Panel 4: segregating sites (theta={theta})")
    ax4.legend(fontsize=8)

    fig.subplots_adjust(top=0.92, bottom=0.07, left=0.06, right=0.97)
    return fig


# =============================================================================
# MAIN
# =============================================================================
if __name__ == "__main__":
    run_validation()

    print(" DISPLAY RUN")
    print("-" * 70)
    print(f"   n={N_SAMPLE}  theta={THETA}  R={R}  SEED={SEED}")
    print(f"   E[T_MRCA] = {expected_tmrca(N_SAMPLE):.4f}   "
          f"E[L] = {expected_length(N_SAMPLE):.4f}   "
          f"E[S] = {expected_seg_sites(N_SAMPLE, THETA):.4f}")
    print("-" * 70)

    make_figure(N_SAMPLE, THETA, R, SEED)
    plt.show()
