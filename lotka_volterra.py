"""
lotka_volterra.py
=================

The Lotka-Volterra equations -- the canonical *analytic* models of population
dynamics. This file is the equation-based twin of the agent-based ecosystem in
this repo (``evolution_ecosystem.py``). Where that simulation grows populations
out of many individual organisms interacting on a grid, here the very same
ecological behaviours fall straight out of a handful of coupled ordinary
differential equations.

Two classic models are implemented:

(A) PREDATOR-PREY (the original Lotka-Volterra system)
    dx/dt = a*x - b*x*y      (prey  x: grows on its own, eaten by predators)
    dy/dt = -c*y + d*x*y      (predator y: starves on its own, grows by eating)

    With no predators the prey grow exponentially; with no prey the predators
    die off exponentially. Coupled, they chase each other forever: a rise in
    prey feeds a rise in predators, which then crashes the prey, which then
    starves the predators, and round it goes. The result is the famous lagged
    boom-and-bust *predator-prey cycle*. Mathematically every trajectory is a
    CLOSED ORBIT looping around the interior equilibrium

        x* = c/d ,   y* = a/b

    and the quantity

        V(x,y) = d*x - c*ln(x) + b*y - a*ln(y)

    is conserved (constant) along every orbit -- the system never settles, it
    just circles. A neat identity: the *time-average* of each population over a
    full cycle equals its equilibrium value (<x> = x*, <y> = y*).

(B) TWO-SPECIES COMPETITION (logistic growth + interspecific competition)
    dN1/dt = r1*N1*(K1 - N1 - a12*N2)/K1
    dN2/dt = r2*N2*(K2 - N2 - a21*N1)/K2

    Each species grows logistically toward its own carrying capacity K, but
    each also suppresses the other (a12 = effect of species 2 on species 1,
    a21 = effect of species 1 on species 2). The coexistence equilibrium is

        N1* = (K1 - a12*K2)/(1 - a12*a21)
        N2* = (K2 - a21*K1)/(1 - a12*a21)

    Stable coexistence requires BOTH  a12 < K1/K2  AND  a21 < K2/K1
    (each species limits itself more than it limits its competitor). Otherwise
    one species is driven to zero: the COMPETITIVE EXCLUSION PRINCIPLE -- two
    species competing for exactly the same limiting resource cannot coexist
    indefinitely; one wins. Real coexistence in nature comes from *resource
    partitioning*, i.e. weak enough cross-competition.

This script integrates both systems with a fixed-step RK4 integrator and then
VALIDATES ITSELF against the closed-form results above, printing a PASS/FAIL
report to the console before drawing anything.

References (OpenStax Biology 2e, free textbook):
  - Section 45.4  Population Dynamics and Regulation -- logistic growth and the
    predator-prey cycle (lynx/hare boom-and-bust).
  - Section 45.6  Community Ecology -- the competitive exclusion principle and
    resource partitioning.

Run headless (no window):
    PowerShell:  $env:MPLBACKEND="Agg"; python lotka_volterra.py

-------------------------------------------------------------------------------
REFERENCES  (full bibliography in REFERENCES.bib / docs/REFERENCES.md)
-------------------------------------------------------------------------------
  * Lotka, A.J. (1925). Elements of Physical Biology. Williams & Wilkins.
  * Volterra, V. (1926). Fluctuations in the abundance of a species considered
    mathematically. Nature 118(2972), 558-560.  -> predator-prey cycles.
  * Hardin, G. (1960). The competitive exclusion principle. Science 131(3409),
    1292-1297.
  * MacArthur, R. & Levins, R. (1967). The limiting similarity, convergence,
    and divergence of coexisting species. Am. Nat. 101(921), 377-385.
  * Gotelli, N.J. (2008). A Primer of Ecology (4th ed.). Sinauer.
Maps to OpenStax Biology 2e Sections 45.4 and 45.6.
"""

import numpy as np
import matplotlib

import matplotlib.pyplot as plt


# ===========================================================================
# PARAMETERS
# ===========================================================================

# --- (A) Predator-prey ----------------------------------------------------
PP_A = 1.0    # a: prey intrinsic growth rate
PP_B = 0.1    # b: predation rate (prey lost per predator encounter)
PP_C = 1.5    # c: predator death rate (starvation without prey)
PP_D = 0.075  # d: predator growth efficiency per prey eaten

PP_X0 = 10.0  # initial prey population
PP_Y0 = 5.0   # initial predator population

PP_DT = 0.001        # RK4 time step (small -> accurate, conserves V well)
PP_T_MAX = 40.0      # total integration time (several cycles)

# Analytic interior equilibrium and conserved quantity for predator-prey.
PP_XSTAR = PP_C / PP_D   # x* = c/d
PP_YSTAR = PP_A / PP_B   # y* = a/b


# --- (B) Two-species competition ------------------------------------------
# Coexistence parameter set: a12 < K1/K2 AND a21 < K2/K1  -> stable coexistence.
CO_R1, CO_R2 = 1.0, 0.8
CO_K1, CO_K2 = 1000.0, 800.0
CO_A12, CO_A21 = 0.5, 0.6     # both weak: 0.5 < 1000/800=1.25 ; 0.6 < 800/1000=0.8
CO_N1_0, CO_N2_0 = 100.0, 50.0

# Exclusion parameter set: a12 too large -> species 1 driven toward 0.
EX_R1, EX_R2 = 1.0, 0.8
EX_K1, EX_K2 = 1000.0, 800.0
EX_A12, EX_A21 = 1.6, 0.4     # a12=1.6 > K1/K2=1.25  -> species 1 excluded
EX_N1_0, EX_N2_0 = 100.0, 50.0

COMP_DT = 0.01
COMP_T_MAX = 80.0


# ===========================================================================
# RK4 INTEGRATOR (fixed step)
# ===========================================================================

def rk4_integrate(deriv, state0, dt, t_max):
    """Integrate dstate/dt = deriv(state) with classic 4th-order Runge-Kutta.

    Returns (t, Y) where t is shape (N,) and Y is shape (N, ndim).
    """
    n_steps = int(round(t_max / dt))
    state = np.array(state0, dtype=float)
    t = np.empty(n_steps + 1)
    Y = np.empty((n_steps + 1, state.size))
    t[0] = 0.0
    Y[0] = state
    for i in range(n_steps):
        k1 = deriv(state)
        k2 = deriv(state + 0.5 * dt * k1)
        k3 = deriv(state + 0.5 * dt * k2)
        k4 = deriv(state + dt * k3)
        state = state + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        t[i + 1] = (i + 1) * dt
        Y[i + 1] = state
    return t, Y


# ===========================================================================
# MODEL DERIVATIVES
# ===========================================================================

def predator_prey_deriv(s):
    """dx/dt = a*x - b*x*y ;  dy/dt = -c*y + d*x*y"""
    x, y = s
    dx = PP_A * x - PP_B * x * y
    dy = -PP_C * y + PP_D * x * y
    return np.array([dx, dy])


def pp_conserved(x, y):
    """Conserved quantity V(x,y) = d*x - c*ln(x) + b*y - a*ln(y)."""
    return PP_D * x - PP_C * np.log(x) + PP_B * y - PP_A * np.log(y)


def make_competition_deriv(r1, r2, K1, K2, a12, a21):
    """Build a derivative function for the two-species competition model."""
    def deriv(s):
        N1, N2 = s
        dN1 = r1 * N1 * (K1 - N1 - a12 * N2) / K1
        dN2 = r2 * N2 * (K2 - N2 - a21 * N1) / K2
        return np.array([dN1, dN2])
    return deriv


def competition_equilibrium(K1, K2, a12, a21):
    """Coexistence equilibrium (N1*, N2*)."""
    denom = 1.0 - a12 * a21
    N1 = (K1 - a12 * K2) / denom
    N2 = (K2 - a21 * K1) / denom
    return N1, N2


# ===========================================================================
# RUN INTEGRATIONS
# ===========================================================================

# (A) Predator-prey
pp_t, pp_Y = rk4_integrate(predator_prey_deriv, [PP_X0, PP_Y0], PP_DT, PP_T_MAX)
pp_x, pp_y = pp_Y[:, 0], pp_Y[:, 1]
pp_V = pp_conserved(pp_x, pp_y)

# (B) Competition -- coexistence
co_deriv = make_competition_deriv(CO_R1, CO_R2, CO_K1, CO_K2, CO_A12, CO_A21)
co_t, co_Y = rk4_integrate(co_deriv, [CO_N1_0, CO_N2_0], COMP_DT, COMP_T_MAX)
co_N1, co_N2 = co_Y[:, 0], co_Y[:, 1]
co_N1_star, co_N2_star = competition_equilibrium(CO_K1, CO_K2, CO_A12, CO_A21)

# (B) Competition -- exclusion
ex_deriv = make_competition_deriv(EX_R1, EX_R2, EX_K1, EX_K2, EX_A12, EX_A21)
ex_t, ex_Y = rk4_integrate(ex_deriv, [EX_N1_0, EX_N2_0], COMP_DT, COMP_T_MAX)
ex_N1, ex_N2 = ex_Y[:, 0], ex_Y[:, 1]


# ===========================================================================
# SELF-VALIDATION
# ===========================================================================

def estimate_period_indices(x):
    """Find indices of successive upward crossings of the mean of x.

    Returns the list of crossing indices; the span between the first and last
    encloses an integer number of full cycles, useful for time-averaging.
    """
    mean = x.mean()
    above = x > mean
    # rising edges: was below, now above
    crossings = np.where((~above[:-1]) & (above[1:]))[0] + 1
    return crossings


def run_validation():
    lines = []
    all_pass = True
    lines.append("=" * 70)
    lines.append("VALIDATION  (analytic Lotka-Volterra vs. RK4 numerical integration)")
    lines.append("=" * 70)

    # --- Test 1: predator-prey conservation of V -------------------------
    V0 = pp_V[0]
    rel_dev = np.max(np.abs(pp_V - V0) / np.abs(V0))
    tol1 = 1e-2
    ok1 = rel_dev < tol1
    all_pass &= ok1
    lines.append("")
    lines.append("[1] Predator-prey: conservation of V(x,y) = d*x - c*ln(x) + b*y - a*ln(y)")
    lines.append("      V(0)                 = {:.6f}".format(V0))
    lines.append("      max relative drift   = {:.3e}   (tol < {:.0e})".format(rel_dev, tol1))
    lines.append("      result               = {}".format("PASS" if ok1 else "FAIL"))

    # --- Test 2: predator-prey time-average identity ---------------------
    cr = estimate_period_indices(pp_x)
    if len(cr) >= 2:
        i0, i1 = cr[0], cr[-1]
        avg_x = np.trapezoid(pp_x[i0:i1 + 1], pp_t[i0:i1 + 1]) / (pp_t[i1] - pp_t[i0])
        avg_y = np.trapezoid(pp_y[i0:i1 + 1], pp_t[i0:i1 + 1]) / (pp_t[i1] - pp_t[i0])
    else:
        avg_x, avg_y = np.nan, np.nan
    err_x = abs(avg_x - PP_XSTAR) / PP_XSTAR
    err_y = abs(avg_y - PP_YSTAR) / PP_YSTAR
    tol2 = 0.05
    ok2 = (err_x < tol2) and (err_y < tol2)
    all_pass &= ok2
    lines.append("")
    lines.append("[2] Predator-prey: time-average over whole cycles  ==  equilibrium")
    lines.append("      <x> = {:8.4f}   x* = c/d = {:8.4f}   rel.err = {:.3e}".format(avg_x, PP_XSTAR, err_x))
    lines.append("      <y> = {:8.4f}   y* = a/b = {:8.4f}   rel.err = {:.3e}".format(avg_y, PP_YSTAR, err_y))
    lines.append("      (tol < {:.0%})".format(tol2))
    lines.append("      result               = {}".format("PASS" if ok2 else "FAIL"))

    # --- Test 3: competition coexistence reaches (N1*, N2*) --------------
    fin_N1, fin_N2 = co_N1[-1], co_N2[-1]
    e1 = abs(fin_N1 - co_N1_star) / co_N1_star
    e2 = abs(fin_N2 - co_N2_star) / co_N2_star
    tol3 = 0.01
    ok3 = (e1 < tol3) and (e2 < tol3)
    all_pass &= ok3
    lines.append("")
    lines.append("[3] Competition (coexistence): steady state -> analytic equilibrium")
    lines.append("      N1 final = {:8.3f}   N1* = {:8.3f}   rel.err = {:.3e}".format(fin_N1, co_N1_star, e1))
    lines.append("      N2 final = {:8.3f}   N2* = {:8.3f}   rel.err = {:.3e}".format(fin_N2, co_N2_star, e2))
    lines.append("      (tol < {:.0%})".format(tol3))
    lines.append("      result               = {}".format("PASS" if ok3 else "FAIL"))

    # --- Test 4: competition exclusion (one -> 0, other -> K) ------------
    fin_e1, fin_e2 = ex_N1[-1], ex_N2[-1]
    # a12 too large -> species 1 excluded -> N1 -> 0, N2 -> K2
    loser_small = fin_e1 < 1e-2 * EX_K1
    winner_atK = abs(fin_e2 - EX_K2) / EX_K2 < tol3
    ok4 = loser_small and winner_atK
    all_pass &= ok4
    lines.append("")
    lines.append("[4] Competition (exclusion): one species -> 0, other -> carrying cap.")
    lines.append("      N1 final = {:8.4f}  (-> 0 ; < 1% of K1={:.0f}?  {})".format(
        fin_e1, EX_K1, "yes" if loser_small else "NO"))
    lines.append("      N2 final = {:8.3f}  (-> K2={:.0f}? within 1%?  {})".format(
        fin_e2, EX_K2, "yes" if winner_atK else "NO"))
    lines.append("      result               = {}".format("PASS" if ok4 else "FAIL"))

    lines.append("")
    lines.append("-" * 70)
    lines.append("OVERALL: {}".format("ALL TESTS PASS" if all_pass else "SOME TESTS FAILED"))
    lines.append("=" * 70)
    print("\n".join(lines))
    return all_pass


# ===========================================================================
# PLOTTING
# ===========================================================================

def build_figures():
    # ---- Figure 1: predator-prey ----
    fig1, (ax_ts, ax_pp) = plt.subplots(1, 2, figsize=(13, 5.5))
    fig1.suptitle("Lotka-Volterra Predator-Prey  (analytic twin of the agent-based ecosystem)",
                  fontsize=13, fontweight="bold")

    ax_ts.plot(pp_t, pp_x, color="#1f77b4", label="prey  x(t)")
    ax_ts.plot(pp_t, pp_y, color="#d62728", label="predator  y(t)")
    ax_ts.set_xlabel("time")
    ax_ts.set_ylabel("population")
    ax_ts.set_title("Time series: lagged boom-and-bust cycle")
    ax_ts.legend(loc="upper right")
    ax_ts.grid(alpha=0.3)
    ax_ts.text(0.02, 0.97,
               "now: x={:.2f}, y={:.2f}\nx*=c/d={:.2f}, y*=a/b={:.2f}\nV={:.4f} (conserved)".format(
                   pp_x[-1], pp_y[-1], PP_XSTAR, PP_YSTAR, pp_V[0]),
               transform=ax_ts.transAxes, va="top", ha="left", fontsize=9,
               bbox=dict(boxstyle="round", fc="white", alpha=0.8))

    ax_pp.plot(pp_x, pp_y, color="#2ca02c", lw=1.0, label="trajectory (closed orbit)")
    ax_pp.plot(PP_X0, PP_Y0, "ko", ms=5, label="start")
    ax_pp.plot(PP_XSTAR, PP_YSTAR, "m*", ms=16,
               label="equilibrium (x*={:.1f}, y*={:.1f})".format(PP_XSTAR, PP_YSTAR))
    ax_pp.set_xlabel("prey  x")
    ax_pp.set_ylabel("predator  y")
    ax_pp.set_title("Phase portrait: closed orbit around (x*, y*)")
    ax_pp.legend(loc="upper right", fontsize=8)
    ax_pp.grid(alpha=0.3)
    fig1.tight_layout(rect=(0, 0, 1, 0.96))

    # ---- Figure 2: competition ----
    fig2, axes = plt.subplots(1, 3, figsize=(17, 5.5))
    fig2.suptitle("Lotka-Volterra Competition: coexistence vs. competitive exclusion",
                  fontsize=13, fontweight="bold")

    # coexistence time series
    axc = axes[0]
    axc.plot(co_t, co_N1, color="#1f77b4", label="N1(t)")
    axc.plot(co_t, co_N2, color="#ff7f0e", label="N2(t)")
    axc.axhline(co_N1_star, color="#1f77b4", ls="--", alpha=0.6)
    axc.axhline(co_N2_star, color="#ff7f0e", ls="--", alpha=0.6)
    axc.set_title("Coexistence (a12<K1/K2 and a21<K2/K1)")
    axc.set_xlabel("time")
    axc.set_ylabel("population")
    axc.legend(loc="lower right")
    axc.grid(alpha=0.3)
    axc.text(0.03, 0.97,
             "N1*={:.1f}  N2*={:.1f}\nfinal: {:.1f}, {:.1f}".format(
                 co_N1_star, co_N2_star, co_N1[-1], co_N2[-1]),
             transform=axc.transAxes, va="top", fontsize=9,
             bbox=dict(boxstyle="round", fc="white", alpha=0.8))

    # exclusion time series
    axe = axes[1]
    axe.plot(ex_t, ex_N1, color="#1f77b4", label="N1(t) -> 0 (excluded)")
    axe.plot(ex_t, ex_N2, color="#ff7f0e", label="N2(t) -> K2 (wins)")
    axe.axhline(EX_K2, color="#ff7f0e", ls="--", alpha=0.6)
    axe.set_title("Competitive exclusion (a12 > K1/K2)")
    axe.set_xlabel("time")
    axe.set_ylabel("population")
    axe.legend(loc="center right")
    axe.grid(alpha=0.3)
    axe.text(0.03, 0.55,
             "final: N1={:.2f}, N2={:.1f}\nK2={:.0f}".format(ex_N1[-1], ex_N2[-1], EX_K2),
             transform=axe.transAxes, va="top", fontsize=9,
             bbox=dict(boxstyle="round", fc="white", alpha=0.8))

    # phase plane with nullclines (coexistence case)
    axp = axes[2]
    axp.plot(co_N1, co_N2, color="#2ca02c", lw=1.5, label="trajectory")
    axp.plot(CO_N1_0, CO_N2_0, "ko", ms=5, label="start")
    # N1 nullcline: K1 - N1 - a12*N2 = 0  -> N1 = K1 - a12*N2
    n2_line = np.linspace(0, max(CO_K2, co_N2_star) * 1.2, 50)
    n1_nc = CO_K1 - CO_A12 * n2_line
    axp.plot(n1_nc, n2_line, color="#1f77b4", ls="--", label="dN1/dt=0 nullcline")
    # N2 nullcline: K2 - N2 - a21*N1 = 0  -> N2 = K2 - a21*N1
    n1_line = np.linspace(0, max(CO_K1, co_N1_star) * 1.2, 50)
    n2_nc = CO_K2 - CO_A21 * n1_line
    axp.plot(n1_line, n2_nc, color="#ff7f0e", ls="--", label="dN2/dt=0 nullcline")
    axp.plot(co_N1_star, co_N2_star, "m*", ms=16,
             label="coexistence eq. ({:.0f}, {:.0f})".format(co_N1_star, co_N2_star))
    axp.set_xlim(0, CO_K1 * 1.1)
    axp.set_ylim(0, CO_K2 * 1.1)
    axp.set_title("Phase plane + zero-growth nullclines (coexistence)")
    axp.set_xlabel("N1")
    axp.set_ylabel("N2")
    axp.legend(loc="upper right", fontsize=8)
    axp.grid(alpha=0.3)

    fig2.tight_layout(rect=(0, 0, 1, 0.96))
    return fig1, fig2


# ===========================================================================
# MAIN
# ===========================================================================

if __name__ == "__main__":
    run_validation()
    build_figures()
    plt.show()
