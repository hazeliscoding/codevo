"""
replicator_game.py
==================

EVOLUTIONARY GAME THEORY via the REPLICATOR DYNAMICS, and the
Evolutionarily Stable Strategy (ESS) — the model behind FREQUENCY-DEPENDENT
selection.

-----------------------------------------------------------------------------
PLAIN-ENGLISH BACKGROUND
-----------------------------------------------------------------------------
In ordinary natural selection, an allele has some fixed fitness and the better
allele simply wins. But for many *behavioral* and *social* traits, how good a
strategy is DEPENDS ON WHAT EVERYONE ELSE IS DOING. The payoff to "be
aggressive" is high when rivals are meek and low when rivals are also
aggressive (you get hurt). This is FREQUENCY-DEPENDENT SELECTION: the fitness
of a strategy is a function of its own frequency in the population.

A game is summarized by a PAYOFF MATRIX. With two strategies, entry a_ij is the
payoff to a player using strategy i when meeting a player using strategy j.
If x is the frequency of strategy 1 (so 1-x is strategy 2), the EXPECTED
PAYOFFS ("fitnesses") are:

    W1(x) = a11*x + a12*(1-x)        # payoff to strategy 1
    W2(x) = a21*x + a22*(1-x)        # payoff to strategy 2
    Wbar  = x*W1 + (1-x)*W2          # mean population payoff

The REPLICATOR EQUATION says strategies that do better than average grow:

    dx/dt = x * (W1 - Wbar) = x*(1-x)*(W1 - W2)

Note the x*(1-x) factor: selection vanishes when a strategy is absent (x=0) or
fixed (x=1). In between, the sign of (W1 - W2) decides which way x moves.

An EVOLUTIONARILY STABLE STRATEGY (ESS) is a strategy that, once it is common
in the population, CANNOT BE INVADED by any rare mutant strategy: every mutant
does worse than the resident, so selection drives the mutant back out. An ESS
shows up here as a STABLE rest point of the replicator equation (dx/dt = 0 and
the dynamics push back toward it).

WHY "BEING RARE" CAN BE FAVORED (negative frequency-dependence):
When a strategy is rare, it mostly meets the OTHER strategy. If meeting the
other strategy pays well, the rare strategy is favored and grows — but as it
grows it starts meeting itself, its payoff falls, and growth stops. This
self-limiting feedback (rare is good, common is bad) pins the population at an
intermediate MIXED equilibrium and is exactly what maintains polymorphism /
coexistence. The classic example is HAWK vs DOVE: Hawks beat Doves but Hawks
ruin each other, so neither can take over and they settle at x*_Hawk = V/C.
(Contrast with POSITIVE frequency-dependence in coordination games, where being
common is good — that gives bistability, not a stable mix.)

This is the textbook account of frequency-dependent selection in
OpenStax Biology 2e, Section 19.3 ("Adaptive Evolution" — frequency-dependent
selection), which uses the side-blotched lizard rock-paper-scissors morphs as a
real-world example of fitness depending on morph frequency.

CONNECTION TO THE REPO'S ECOSYSTEM SIM:
The Hawk-Dove mixed ESS is the SAME mathematical story as stable COEXISTENCE in
the ecosystem simulation: a negative-feedback term (here, "common is bad")
holds two types together at an interior equilibrium instead of letting one
exclude the other, just as the ecosystem's coexistence depends on each species
being held in check as it becomes abundant.

-----------------------------------------------------------------------------
The three classic games implemented here (each with a KNOWN analytic outcome):

  HAWK_DOVE      -> interior MIXED ESS at x*_Hawk = V/C   (V < C)
  PRISONERS      -> defection dominates; cooperation -> 0
  STAG_HUNT      -> BISTABLE: two stable pure equilibria, unstable interior
                    threshold; outcome depends on the initial frequency.

The script INTEGRATES the replicator equation (RK4) and VALIDATES the numerical
trajectories against these analytic predictions, printing a VALIDATION block to
the console before showing the plots.

-------------------------------------------------------------------------------
REFERENCES  (full bibliography in REFERENCES.bib / docs/REFERENCES.md)
-------------------------------------------------------------------------------
  * Maynard Smith, J. & Price, G.R. (1973). The logic of animal conflict.
    Nature 246(5427), 15-18.  -> the ESS concept (Hawk-Dove).
  * Maynard Smith, J. (1982). Evolution and the Theory of Games. Cambridge UP.
  * Hofbauer, J. & Sigmund, K. (1998). Evolutionary Games and Population
    Dynamics. Cambridge UP.  -> the replicator equation.
  * Nowak, M.A. (2006). Evolutionary Dynamics. Harvard UP.
Maps to OpenStax Biology 2e Section 19.3 (frequency-dependent selection).
"""

import numpy as np
import matplotlib.pyplot as plt

# =============================================================================
# PARAMETERS  (edit these)
# =============================================================================

# ---- Hawk-Dove resource/cost (must have V < C for an interior mixed ESS) ----
V = 2.0          # value of the contested resource
C = 4.0          # cost of an escalated (Hawk vs Hawk) fight; need V < C
#   Hawk-Dove payoff matrix (row = focal strategy, col = opponent):
#       strategy 1 = HAWK, strategy 2 = DOVE
#       H vs H = (V-C)/2 ,  H vs D = V
#       D vs H = 0       ,  D vs D = V/2
#   Analytic interior ESS:  x*_Hawk = V / C

# ---- Prisoner's Dilemma (strategy 1 = COOPERATE, strategy 2 = DEFECT) -------
#   Standard ordering T > R > P > S with R > (T+S)/2.
PD_R = 3.0       # Reward: both cooperate
PD_S = 0.0       # Sucker: you cooperate, they defect
PD_T = 5.0       # Temptation: you defect, they cooperate
PD_P = 1.0       # Punishment: both defect
#   Defection strictly dominates -> cooperation frequency -> 0.

# ---- Stag Hunt / Coordination (strategy 1 = STAG, strategy 2 = HARE) -------
#   Coordination payoffs: matching is good; Stag-Stag best, Hare safe.
SH_STAG_STAG = 4.0   # both hunt stag (big shared payoff)
SH_STAG_HARE = 0.0   # you go for stag, partner bails -> you get nothing
SH_HARE_STAG = 3.0   # you take the safe hare while partner chases stag
SH_HARE_HARE = 3.0   # both take hare (safe)
#   Bistable: stable at x=0 and x=1, unstable interior threshold x_t.

# ---- Integration / simulation controls -------------------------------------
DT = 0.01            # time step for the RK4 integrator (small)
T_TOTAL = 30.0       # total integration time
INITIAL_CONDITIONS = [0.02, 0.1, 0.3, 0.5, 0.7, 0.9, 0.98]  # starting x values
TOL = 1e-2           # convergence tolerance for validation

# Which game to display in the figure: "HAWK_DOVE", "PRISONERS", or "STAG_HUNT"
GAME_TO_PLOT = "HAWK_DOVE"


# =============================================================================
# GAME DEFINITIONS
# =============================================================================

def payoff_matrix(game):
    """Return the 2x2 payoff matrix A (A[i][j] = payoff to strat i vs strat j)
    plus human-readable strategy labels for (strategy 1, strategy 2)."""
    if game == "HAWK_DOVE":
        A = np.array([[(V - C) / 2.0, V],
                      [0.0,           V / 2.0]])
        return A, ("Hawk", "Dove")
    elif game == "PRISONERS":
        A = np.array([[PD_R, PD_S],
                      [PD_T, PD_P]])
        return A, ("Cooperate", "Defect")
    elif game == "STAG_HUNT":
        A = np.array([[SH_STAG_STAG, SH_STAG_HARE],
                      [SH_HARE_STAG, SH_HARE_HARE]])
        return A, ("Stag", "Hare")
    else:
        raise ValueError(f"Unknown game: {game}")


def fitnesses(x, A):
    """Expected payoffs W1, W2 and the mean payoff Wbar at frequency x."""
    W1 = A[0, 0] * x + A[0, 1] * (1.0 - x)
    W2 = A[1, 0] * x + A[1, 1] * (1.0 - x)
    Wbar = x * W1 + (1.0 - x) * W2
    return W1, W2, Wbar


def replicator_rhs(x, A):
    """dx/dt = x*(1-x)*(W1 - W2)."""
    W1, W2, _ = fitnesses(x, A)
    return x * (1.0 - x) * (W1 - W2)


def integrate(x0, A, dt=DT, T=T_TOTAL):
    """Integrate the replicator equation with classic RK4. Returns (t, x)."""
    n = int(round(T / dt))
    t = np.linspace(0.0, T, n + 1)
    x = np.empty(n + 1)
    x[0] = x0
    for i in range(n):
        xi = x[i]
        k1 = replicator_rhs(xi, A)
        k2 = replicator_rhs(xi + 0.5 * dt * k1, A)
        k3 = replicator_rhs(xi + 0.5 * dt * k2, A)
        k4 = replicator_rhs(xi + dt * k3, A)
        xn = xi + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
        # keep on the simplex [0, 1] despite floating point drift
        x[i + 1] = min(1.0, max(0.0, xn))
    return t, x


def analytic_interior_eq(A):
    """Interior rest point x* solving W1(x) = W2(x), if one exists in (0,1).
    Returns (x_star or None, is_stable). Stability from sign of d/dx (W1-W2)."""
    # W1 - W2 = m*x + b, linear in x.
    b = A[0, 1] - A[1, 1]                       # constant term
    m = (A[0, 0] - A[0, 1]) - (A[1, 0] - A[1, 1])  # slope
    if abs(m) < 1e-12:
        return None, None
    x_star = -b / m
    if not (0.0 < x_star < 1.0):
        return None, None
    # Interior point is STABLE (an ESS) when (W1-W2) is decreasing through it,
    # i.e. slope m < 0 (negative frequency-dependence). m > 0 -> unstable.
    return x_star, (m < 0.0)


# =============================================================================
# SELF-VALIDATION
# =============================================================================

def run_validation():
    lines = []
    all_pass = True

    def log(s):
        lines.append(s)

    log("=" * 70)
    log("VALIDATION  —  replicator dynamics vs analytic ESS predictions")
    log("=" * 70)

    # ---- 1) HAWK-DOVE: converge to mixed ESS x* = V/C --------------------
    A_hd, _ = payoff_matrix("HAWK_DOVE")
    x_pred = V / C
    log("")
    log(f"[1] HAWK-DOVE  (V={V}, C={C}, requires V<C: {V < C})")
    log(f"    Analytic interior ESS  x*_Hawk = V/C = {x_pred:.6f}")
    hd_pass = True
    for x0 in (0.1, 0.5, 0.9):
        _, x = integrate(x0, A_hd)
        xf = x[-1]
        ok = abs(xf - x_pred) < TOL
        hd_pass = hd_pass and ok
        log(f"    init x0={x0:>4}  -> final x={xf:.6f}  "
            f"(|err|={abs(xf - x_pred):.2e})  {'PASS' if ok else 'FAIL'}")
    # also confirm the solver flags it as a stable interior equilibrium
    xs, stable = analytic_interior_eq(A_hd)
    log(f"    solver interior eq = {xs:.6f}, stable(ESS) = {stable}")
    hd_pass = hd_pass and (xs is not None) and stable and abs(xs - x_pred) < TOL
    log(f"    ==> HAWK-DOVE: {'PASS' if hd_pass else 'FAIL'}")
    all_pass = all_pass and hd_pass

    # ---- 2) PRISONER'S DILEMMA: cooperation -> 0 -------------------------
    A_pd, _ = payoff_matrix("PRISONERS")
    log("")
    log(f"[2] PRISONER'S DILEMMA  (R={PD_R}, S={PD_S}, T={PD_T}, P={PD_P})")
    log("    Prediction: defection dominates -> cooperation frequency -> 0")
    pd_pass = True
    for x0 in (0.1, 0.5, 0.9):
        _, x = integrate(x0, A_pd)
        xf = x[-1]
        ok = abs(xf - 0.0) < TOL
        pd_pass = pd_pass and ok
        log(f"    init coop x0={x0:>4} -> final coop x={xf:.6e}  "
            f"{'PASS' if ok else 'FAIL'}")
    log(f"    ==> PRISONER'S DILEMMA: {'PASS' if pd_pass else 'FAIL'}")
    all_pass = all_pass and pd_pass

    # ---- 3) STAG HUNT: bistability about unstable threshold --------------
    A_sh, _ = payoff_matrix("STAG_HUNT")
    x_t, stable_t = analytic_interior_eq(A_sh)
    log("")
    log("[3] STAG HUNT / COORDINATION")
    log(f"    Unstable interior threshold x_t = {x_t:.6f} (stable={stable_t})")
    log("    Prediction: x0 below x_t -> 0 (all Hare); x0 above x_t -> 1 (all Stag)")
    below0 = max(0.0, x_t - 0.1)
    above0 = min(1.0, x_t + 0.1)
    _, xb = integrate(below0, A_sh)
    _, xa = integrate(above0, A_sh)
    ok_below = abs(xb[-1] - 0.0) < TOL
    ok_above = abs(xa[-1] - 1.0) < TOL
    sh_pass = (x_t is not None) and (not stable_t) and ok_below and ok_above
    log(f"    init x0={below0:.4f} (below) -> final x={xb[-1]:.6e}  "
        f"{'PASS' if ok_below else 'FAIL'}")
    log(f"    init x0={above0:.4f} (above) -> final x={xa[-1]:.6f}  "
        f"{'PASS' if ok_above else 'FAIL'}")
    log(f"    bistability confirmed (two basins separated by x_t): "
        f"{'PASS' if sh_pass else 'FAIL'}")
    log(f"    ==> STAG HUNT: {'PASS' if sh_pass else 'FAIL'}")
    all_pass = all_pass and sh_pass

    log("")
    log("-" * 70)
    log(f"OVERALL: {'ALL VALIDATIONS PASS' if all_pass else 'SOME VALIDATIONS FAILED'}")
    log("=" * 70)

    print("\n".join(lines))
    return all_pass


# =============================================================================
# VISUALS
# =============================================================================

def make_figure(game):
    A, (lab1, lab2) = payoff_matrix(game)
    x_star, stable = analytic_interior_eq(A)

    fig = plt.figure(figsize=(13, 6.5))
    fig.suptitle(f"Replicator Dynamics — {game}   "
                 f"(strategy 1 = {lab1}, strategy 2 = {lab2})",
                 fontsize=13, fontweight="bold")

    # ---- LEFT: x(t) trajectories from several initial conditions ---------
    ax1 = fig.add_axes([0.07, 0.10, 0.50, 0.78])
    finals = []
    for x0 in INITIAL_CONDITIONS:
        t, x = integrate(x0, A)
        finals.append(x[-1])
        ax1.plot(t, x, lw=1.6, alpha=0.9)
    ax1.set_xlabel("time t")
    ax1.set_ylabel(f"x = frequency of {lab1}")
    ax1.set_ylim(-0.03, 1.03)
    ax1.set_title("x(t) from several initial frequencies")
    ax1.grid(alpha=0.3)

    # analytic attractor lines
    if game == "HAWK_DOVE":
        attractor = V / C
        ax1.axhline(attractor, ls="--", color="crimson", lw=2,
                    label=f"analytic ESS x* = V/C = {attractor:.3f}")
    elif game == "PRISONERS":
        ax1.axhline(0.0, ls="--", color="crimson", lw=2,
                    label="analytic attractor x* = 0")
    elif game == "STAG_HUNT":
        ax1.axhline(0.0, ls="--", color="seagreen", lw=2,
                    label="stable eq x = 0 (all Hare)")
        ax1.axhline(1.0, ls="--", color="navy", lw=2,
                    label="stable eq x = 1 (all Stag)")
        if x_star is not None:
            ax1.axhline(x_star, ls=":", color="crimson", lw=2,
                        label=f"unstable threshold x_t = {x_star:.3f}")
    ax1.legend(loc="center right", fontsize=8)

    # ---- RIGHT TOP: payoff matrix + fitness curves -----------------------
    ax2 = fig.add_axes([0.64, 0.42, 0.32, 0.46])
    xs = np.linspace(0, 1, 400)
    W1 = A[0, 0] * xs + A[0, 1] * (1 - xs)
    W2 = A[1, 0] * xs + A[1, 1] * (1 - xs)
    Wbar = xs * W1 + (1 - xs) * W2
    ax2.plot(xs, W1, color="navy", lw=2, label=f"W1 ({lab1})")
    ax2.plot(xs, W2, color="darkorange", lw=2, label=f"W2 ({lab2})")
    ax2.plot(xs, Wbar, color="gray", lw=1.2, ls="--", label="mean Wbar")
    if x_star is not None:
        w1s, _, _ = fitnesses(x_star, A)
        mark = "ESS (stable)" if stable else "threshold (unstable)"
        ax2.plot([x_star], [w1s], "o", color="crimson", ms=9,
                 label=f"cross x*={x_star:.3f}\n{mark}")
        ax2.axvline(x_star, ls=":", color="crimson", lw=1)
    ax2.set_xlabel(f"x = freq of {lab1}")
    ax2.set_ylabel("expected payoff")
    ax2.set_title("Fitness curves W1(x), W2(x)")
    ax2.grid(alpha=0.3)
    ax2.legend(fontsize=8, loc="best")

    # ---- RIGHT BOTTOM: payoff matrix + live numbers ----------------------
    ax3 = fig.add_axes([0.64, 0.05, 0.32, 0.30])
    ax3.axis("off")

    # live numbers reported at the midpoint x = 0.5
    x_live = 0.5
    W1l, W2l, Wbarl = fitnesses(x_live, A)
    if game == "HAWK_DOVE":
        ess_txt = f"x* = V/C = {V/C:.3f}  (stable mixed ESS)"
    elif game == "PRISONERS":
        ess_txt = "x* = 0  (defection dominates)"
    else:
        ess_txt = (f"x_t = {x_star:.3f} unstable; stable at x=0 and x=1"
                   if x_star is not None else "bistable: x=0 and x=1")

    txt = (
        "PAYOFF MATRIX  A[i][j] (payoff to i vs j):\n"
        f"            {lab1:>10}   {lab2:>10}\n"
        f"   {lab1:>8}  {A[0,0]:>10.3f}   {A[0,1]:>10.3f}\n"
        f"   {lab2:>8}  {A[1,0]:>10.3f}   {A[1,1]:>10.3f}\n"
        "\n"
        f"LIVE NUMBERS  (at x = {x_live}):\n"
        f"   current x (freq {lab1}) = {x_live:.4f}\n"
        f"   W1 ({lab1})  = {W1l:.4f}\n"
        f"   W2 ({lab2})  = {W2l:.4f}\n"
        f"   mean payoff Wbar = {Wbarl:.4f}\n"
        f"   dx/dt = {replicator_rhs(x_live, A):+.4f}\n"
        "\n"
        f"ANALYTIC PREDICTION:\n   {ess_txt}\n"
        f"   observed finals: "
        f"[{', '.join(f'{f:.3f}' for f in finals)}]"
    )
    ax3.text(0.0, 1.0, txt, va="top", ha="left", family="monospace",
             fontsize=8.5,
             bbox=dict(boxstyle="round", fc="#f3f3f3", ec="gray"))

    return fig


# =============================================================================
# MAIN
# =============================================================================

if __name__ == "__main__":
    ok = run_validation()
    make_figure(GAME_TO_PLOT)
    # Also build the other two figures so all three games render.
    for g in ("PRISONERS", "STAG_HUNT"):
        if g != GAME_TO_PLOT:
            make_figure(g)
    plt.show()
