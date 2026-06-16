"""
MULLER'S RATCHET  -  Why Sex Exists
===================================

An asexual lineage copies its whole genome to its offspring. Deleterious
mutations only ever ADD, never subtract -- so the single best (least-mutated)
class of individuals is a precious, non-renewable resource. Lose it to chance
(drift) and NO asexual individual can ever rebuild a genome that clean: the
minimum mutation load has ratcheted up one notch, irreversibly. Click. Over
time the clicks accumulate, mean fitness slides downward, and a small asexual
population slowly melts. This is MULLER'S RATCHET (Muller 1964; Felsenstein
1974), one of the classic explanations for the evolutionary advantage of SEX.

Sex escapes the ratchet. RECOMBINATION can take two parents -- one carrying the
clean version of gene A, the other the clean version of gene B -- and produce an
offspring clean at BOTH. The least-loaded class is continually REBUILT, so the
mutation-load distribution holds steady at its mutation-selection-balance value
instead of marching upward. That contrast -- asexual load climbs, sexual load
holds -- is exactly what this script demonstrates and validates.

-------------------------------------------------------------------------------
WHAT IS BEING MODELLED
-------------------------------------------------------------------------------
N haploid individuals, each a genome of M loci (mutated / not). Each generation:
  * SELECTION: an individual with k deleterious mutations has fitness (1-s)^k;
    parents are drawn with probability proportional to fitness (Wright-Fisher).
  * REPRODUCTION: ASEXUAL offspring copy one parent's genome; SEXUAL offspring
    recombine two parents freely (each locus from either parent at random).
  * MUTATION: each offspring gains ~Poisson(U) new mutations (U = genome-wide
    deleterious mutation rate); mutations only turn loci on (no back-mutation).

-------------------------------------------------------------------------------
WHY YOU CAN TRUST THIS CODE  (SELF-VALIDATION)
-------------------------------------------------------------------------------
Before drawing, the script checks the simulation against theory, PASS/FAIL:

  1. MUTATION-SELECTION BALANCE (Haigh 1978). In the SEXUAL population the load
     reaches Poisson with mean lambda = U/s, and the least-loaded (zero-mutation)
     class has frequency e^(-U/s) -> count n0 = N * e^(-U/s).
  2. THE RATCHET TURNS. In the ASEXUAL population the minimum mutation count is
     non-decreasing, and after many generations the mean load is well ABOVE the
     sexual population's (which stays near U/s).
  3. SEX HOLDS THE LINE. The sexual mean load stays near U/s for the whole run.
  4. RATE DEPENDS ON n0. A smaller least-loaded class (larger U/s) makes the
     ratchet click faster -- fewer clean individuals to lose.

-------------------------------------------------------------------------------
REFERENCES  (full bibliography in REFERENCES.bib / docs/REFERENCES.md)
-------------------------------------------------------------------------------
  * Muller, H.J. (1964). The relation of recombination to mutational advance.
    Mutation Research 1(1), 2-9.  -> the ratchet idea.
  * Felsenstein, J. (1974). The evolutionary advantage of recombination.
    Genetics 78(2), 737-756.  -> ratchet vs sex, formalised.
  * Haigh, J. (1978). The accumulation of deleterious genes in a population --
    Muller's Ratchet. Theoretical Population Biology 14(2), 251-267.
Maps to OpenStax Biology 2e Section 18.1 (mutation; sexual reproduction as a
source of variation) and 19.2 (genetic drift in small populations).

Run headless (no window):   set MPLBACKEND=Agg  then  python mullers_ratchet.py
Run normally (shows plot):  python mullers_ratchet.py
"""

import numpy as np
import matplotlib.pyplot as plt

# =============================================================================
# PARAMETERS  (display run)
# =============================================================================
N     = 400      # population size (small -> drift -> ratchet turns)
M     = 1500     # loci per genome (large so mutations rarely collide)
U     = 0.30     # genome-wide deleterious mutation rate per generation
S     = 0.03     # selection coefficient per mutation (fitness (1-s)^k)
GENS  = 400      # generations to simulate
SEED  = 31337


# =============================================================================
# CORE ENGINE
# =============================================================================
def new_population(N, M):
    """Start mutation-free (every locus off)."""
    return np.zeros((N, M), dtype=bool)


def step(genome, U, s, sexual, rng):
    """Advance one generation: selection -> reproduction -> mutation.

    Returns the new genome array (N x M)."""
    N, M = genome.shape
    counts = genome.sum(axis=1)
    w = (1.0 - s) ** counts
    w /= w.sum()

    if sexual:
        p1 = rng.choice(N, size=N, p=w)
        p2 = rng.choice(N, size=N, p=w)
        take_p1 = rng.random((N, M)) < 0.5          # free recombination, per locus
        offspring = np.where(take_p1, genome[p1], genome[p2])
    else:
        parents = rng.choice(N, size=N, p=w)
        offspring = genome[parents].copy()           # clonal copy

    # Mutation: turn on each currently-off locus with prob U/M (~Poisson(U) new).
    new_mut = (rng.random((N, M)) < (U / M)) & (~offspring)
    offspring |= new_mut
    return offspring


def run(N, M, U, s, sexual, gens, rng, record=True):
    """Run a population for `gens` generations. Returns history arrays
    (mean_load, min_load, zero_class_count) per generation."""
    genome = new_population(N, M)
    mean_load = np.empty(gens + 1)
    min_load = np.empty(gens + 1, dtype=int)
    n0 = np.empty(gens + 1, dtype=int)
    for t in range(gens + 1):
        counts = genome.sum(axis=1)
        mean_load[t] = counts.mean()
        min_load[t] = counts.min()
        n0[t] = int(np.sum(counts == 0))      # size of the zero-mutation class
        if t < gens:
            genome = step(genome, U, s, sexual, rng)
    return mean_load, min_load, n0


# =============================================================================
# THEORY
# =============================================================================
def haigh_lambda(U, s):
    """Equilibrium mean load under mutation-selection balance: lambda = U/s."""
    return U / s


def haigh_n0(N, U, s):
    """Equilibrium least-loaded (zero-mutation) class size: N * e^(-U/s)."""
    return N * np.exp(-U / s)


# =============================================================================
# SELF-VALIDATION
# =============================================================================
def run_validation():
    print("=" * 70)
    print(" MULLER'S RATCHET SELF-VALIDATION  (simulation vs theory)")
    print("=" * 70)
    all_pass = True
    rng = np.random.default_rng(2024_1234)

    # --- Test 1: mutation-selection balance in a SLOW (large-n0) regime ------
    # U/s = 2  ->  n0 = N e^-2 ~ 0.135 N : least-loaded class is large, ratchet
    # is effectively stalled, so the sexual AND asexual loads sit at lambda=U/s.
    print()
    print("[1] MUTATION-SELECTION BALANCE  (Haigh 1978; slow regime U/s=2)")
    Nb, Ub, sb = 3000, 0.2, 0.1
    lam = haigh_lambda(Ub, sb)
    ml, _, n0 = run(Nb, 1200, Ub, sb, sexual=True, gens=150, rng=rng)
    mean_eq = ml[-50:].mean()                 # average over the last 50 gens
    n0_eq = n0[-50:].mean()
    n0_pred = haigh_n0(Nb, Ub, sb)
    ok1 = abs(mean_eq - lam) / lam < 0.12 and abs(n0_eq - n0_pred) / n0_pred < 0.25
    all_pass &= ok1
    print(f"    lambda=U/s={lam:.2f}: observed mean load={mean_eq:.2f}  "
          f"({'PASS' if abs(mean_eq-lam)/lam<0.12 else 'FAIL'})")
    print(f"    n0 = N e^(-U/s) = {n0_pred:.1f}: observed={n0_eq:.1f}  "
          f"({'PASS' if abs(n0_eq-n0_pred)/n0_pred<0.25 else 'FAIL'})")
    print(f"    -> Test 1 {'PASS' if ok1 else 'FAIL'}")

    # --- Test 2 & 3: the ratchet turns (asexual) but sex holds the line ------
    print()
    print("[2+3] RATCHET vs SEX  (small N, fast regime U/s=10)")
    Nr, Ur, sr, G = 300, 0.3, 0.03, 300
    rng_a = np.random.default_rng(55)
    rng_s = np.random.default_rng(55)
    asx_mean, asx_min, _ = run(Nr, M, Ur, sr, sexual=False, gens=G, rng=rng_a)
    sex_mean, _, _ = run(Nr, M, Ur, sr, sexual=True, gens=G, rng=rng_s)
    lam_r = haigh_lambda(Ur, sr)

    monotonic = bool(np.all(np.diff(asx_min) >= 0))     # ratchet only clicks up
    clicked = asx_min[-1] > asx_min[0]                  # it actually turned
    asex_above_sex = asx_mean[-1] > sex_mean[-1] + 2.0
    sex_near_balance = abs(sex_mean[-50:].mean() - lam_r) / lam_r < 0.20
    ok2 = monotonic and clicked and asex_above_sex
    ok3 = sex_near_balance
    all_pass &= ok2 and ok3
    print(f"    asexual min-load monotone non-decreasing : {monotonic}")
    print(f"    asexual ratchet clicked (min {asx_min[0]} -> {asx_min[-1]}) : {clicked}")
    print(f"    final mean load  asexual={asx_mean[-1]:.1f}  >  sexual={sex_mean[-1]:.1f} : "
          f"{asex_above_sex}")
    print(f"    sexual stays near balance U/s={lam_r:.1f} (obs {sex_mean[-50:].mean():.1f}) : "
          f"{sex_near_balance}")
    print(f"    -> Tests 2+3 {'PASS' if (ok2 and ok3) else 'FAIL'}")

    # --- Test 4: faster ratchet when the least-loaded class is smaller -------
    print()
    print("[4] CLICK RATE depends on n0  (smaller clean class -> faster ratchet)")
    # Bigger U/s -> smaller n0 -> faster clicking. Compare two asexual runs.
    rng_x = np.random.default_rng(7)
    _, min_slow, _ = run(300, M, 0.15, 0.05, sexual=False, gens=250, rng=rng_x)  # U/s=3
    _, min_fast, _ = run(300, M, 0.40, 0.04, sexual=False, gens=250, rng=rng_x)  # U/s=10
    ok4 = min_fast[-1] > min_slow[-1]
    all_pass &= ok4
    print(f"    clicks after 250 gens: U/s=3 -> {min_slow[-1]},  U/s=10 -> {min_fast[-1]}  "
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
def make_figure(N, M, U, s, gens, seed):
    rng_a = np.random.default_rng(seed)
    rng_s = np.random.default_rng(seed)
    asx_mean, asx_min, asx_n0 = run(N, M, U, s, sexual=False, gens=gens, rng=rng_a)
    sex_mean, sex_min, sex_n0 = run(N, M, U, s, sexual=True, gens=gens, rng=rng_s)
    lam = haigh_lambda(U, s)
    gens_axis = np.arange(gens + 1)

    fig = plt.figure(figsize=(14, 9))
    fig.suptitle("Muller's Ratchet  -  asexual load climbs, sex holds the line",
                 fontsize=14, fontweight="bold")
    gs = fig.add_gridspec(2, 2, hspace=0.32, wspace=0.26)

    # Panel 1: mean mutation load over time.
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.plot(gens_axis, asx_mean, color="firebrick", lw=2, label="asexual (ratchet)")
    ax1.plot(gens_axis, sex_mean, color="seagreen", lw=2, label="sexual (recombines)")
    ax1.axhline(lam, color="navy", ls="--", lw=1.5, label=f"balance U/s = {lam:.0f}")
    ax1.set_xlabel("generation")
    ax1.set_ylabel("mean deleterious mutations / genome")
    ax1.set_title("Panel 1: mean mutation load")
    ax1.legend(fontsize=8)

    # Panel 2: the ratchet (minimum load) -- a staircase that only goes up.
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.step(gens_axis, asx_min, color="firebrick", lw=2, where="post",
             label="asexual minimum load (the ratchet)")
    ax2.step(gens_axis, sex_min, color="seagreen", lw=1.5, where="post",
             label="sexual minimum load")
    ax2.set_xlabel("generation")
    ax2.set_ylabel("minimum mutations in any individual")
    ax2.set_title("Panel 2: each upward step is one 'click'")
    ax2.legend(fontsize=8)

    # Panel 3: size of the least-loaded (zero-mutation) class.
    ax3 = fig.add_subplot(gs[1, 0])
    ax3.plot(gens_axis, asx_n0, color="firebrick", lw=1.5, label="asexual")
    ax3.plot(gens_axis, sex_n0, color="seagreen", lw=1.5, label="sexual")
    ax3.axhline(haigh_n0(N, U, s), color="navy", ls="--", lw=1.5,
                label=f"Haigh n0 = N·e^(-U/s) = {haigh_n0(N,U,s):.1f}")
    ax3.set_xlabel("generation")
    ax3.set_ylabel("count with zero mutations")
    ax3.set_title("Panel 3: the clean class (lost first in asexuals)")
    ax3.legend(fontsize=8)

    # Panel 4: live numbers.
    ax4 = fig.add_subplot(gs[1, 1])
    ax4.axis("off")
    txt = (
        "MULLER'S RATCHET\n"
        "----------------\n"
        f"N (population)    : {N}\n"
        f"U (mutation rate) : {U}\n"
        f"s (per mutation)  : {s}\n"
        f"U/s (balance)     : {lam:.1f}\n"
        f"generations       : {gens}\n\n"
        f"asexual clicks    : {asx_min[-1]}  (min load 0 -> {asx_min[-1]})\n"
        f"asexual mean load : {asx_mean[-1]:.1f}\n"
        f"sexual  mean load : {sex_mean[-1]:.1f}\n\n"
        "Mutations only ever add. Without sex,\n"
        "the least-loaded class, once lost to\n"
        "chance, can't be rebuilt -- so the load\n"
        "ratchets upward. Recombination rebuilds\n"
        "it, which is why sex pays off."
    )
    ax4.text(0.02, 0.98, txt, transform=ax4.transAxes, va="top", ha="left",
             fontsize=9.5, family="monospace",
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
    print(f"   N={N}  M={M}  U={U}  s={S}  GENS={GENS}  SEED={SEED}")
    print(f"   balance U/s = {haigh_lambda(U, S):.1f}   "
          f"Haigh n0 = N e^(-U/s) = {haigh_n0(N, U, S):.2f}")
    print("-" * 70)
    make_figure(N, M, U, S, GENS, SEED)
    plt.show()
