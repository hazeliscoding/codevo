"""
Natural Selection Simulator  -  Realistic Edition
=================================================

A continuous-time, agent-based model of evolution. Compared with the simple
version (evolution.py) this adds four features that make it behave a lot more
like real biology:

1. SEXUAL REPRODUCTION + GENETICS
   Every creature is diploid: it carries TWO alleles for each trait. An
   offspring inherits one randomly-chosen allele per trait from EACH parent
   (recombination), then each inherited allele mutates slightly. The expressed
   trait is the average of the two alleles (codominant / quantitative genetics).
   Two sexes: only a female + a male that meet can breed.

2. AGING & OVERLAPPING GENERATIONS
   No hard "reset" between rounds. Time is continuous. Creatures have an age,
   gain/spend energy every step, and young and old live side by side. Death can
   happen at any moment.

3. PROBABILISTIC SURVIVAL & FITNESS
   Nothing is a guaranteed threshold. Each step every creature faces a small,
   continuously-varying probability of death (rising with age, cold, low energy).
   Reproduction is also probabilistic and depends on energy reserves.

4. DYNAMIC ENVIRONMENT
   Food regrows over time in drifting patchy clusters (not uniform), capped by a
   carrying capacity. A slow CLIMATE cycle changes the temperature: warm spells
   are food-rich and favor small, cheap bodies; cold spells are food-poor and
   kill small bodies, favoring large ones. So the optimal body size keeps
   shifting and the population must continually re-adapt (fluctuating selection).

Watch the trait lines on the right: speed & sense ratchet upward (find food
first), while body size OSCILLATES as the climate swings -- that oscillation is
balancing/fluctuating selection, something the simple model can't show.

Run:  python evolution_realistic.py

References (full bibliography in REFERENCES.bib / docs/REFERENCES.md):
  * Falconer, D.S. & Mackay, T.F.C. (1996). Introduction to Quantitative
    Genetics (4th ed.). Longman.  -> heritable polygenic-style traits.
  * Stearns, S.C. (1992). The Evolution of Life Histories. Oxford UP.
    -> aging, energy budgets, trade-offs.
  * Otto, S.P. & Day, T. (2007). A Biologist's Guide to Mathematical Modeling
    in Ecology and Evolution. Princeton UP.
Maps to OpenStax Biology 2e Sections 18.1, 19, and 45.2-45.3.
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

# ----------------------------------------------------------------------
# Parameters  (all the knobs live here)
# ----------------------------------------------------------------------
WORLD          = 100.0     # arena size
START_POP      = 60        # initial creatures
POP_CAP        = 450       # hard ceiling (perf safety net)

# --- food / environment ---
FOOD_CAP       = 360       # carrying capacity for food pellets
REGEN_BASE     = 16.0      # avg pellets added per step (modulated by season)
N_PATCHES      = 4         # number of food clusters
PATCH_SPREAD   = 13.0      # how tight each cluster is
PATCH_DRIFT    = 0.6       # how fast clusters wander
E_FOOD         = 26.0      # energy per pellet eaten
CLIMATE_PERIOD = 900.0     # steps per full warm->cold->warm climate cycle

# --- metabolism / energy ---
BASE_COST      = 0.35      # baseline energy burned per step
MOVE_K         = 0.32      # cost weight for size^3 * speed^2 (movement)
SENSE_K        = 0.016     # cost weight for sense (perception)
E_START        = 24.0      # energy an offspring is born with
def e_max(size):           # energy storage capacity (bigger bodies store more)
    return 55.0 + 38.0 * size

# --- life history ---
MATURITY       = 35        # age at which a creature can breed
MAX_AGE        = 650       # hard lifespan cap
AGE_MORT_A     = 2.0e-4    # Gompertz baseline mortality
AGE_MORT_TAU   = 85.0      # Gompertz scale (smaller -> ages faster)
BASE_MORT      = 4.0e-4    # constant background death risk per step
COLD_K         = 0.016     # how lethal cold is to undersized creatures
COLD_OPT_SIZE  = 1.40      # body size that fully survives the cold

# --- reproduction ---
MATE_RADIUS    = 9.0       # how close a pair must be to breed
P_MATE         = 0.26      # base per-step chance a pair breeds (throttled by density)
CARRYING       = 200       # population carrying capacity (logistic brake)
REPRO_E_FEM    = 30.0      # energy the mother spends (on top of E_START)
REPRO_E_MAL    = 12.0      # energy the father spends
REPRO_FRAC     = 0.62      # must hold at least this fraction of e_max to breed

# --- genetics ---
MUT            = 0.06      # mutation strength (fractional std-dev per allele)
TRAIT_BOUNDS   = {"speed": (0.2, 6.0), "sense": (2.0, 45.0), "size": (0.3, 4.0)}
HERIT_WINDOW   = 4000      # parent-offspring pairs kept for the realized-h^2 estimate
HERIT_MIN_PAIRS = 200      # minimum pairs before reporting realized heritability

SEED = 12
rng = np.random.default_rng(SEED)

FEMALE, MALE = 0, 1


# ----------------------------------------------------------------------
# Simulation
# ----------------------------------------------------------------------
class Sim:
    def __init__(self):
        n = START_POP
        # Diploid genome: two alleles per trait, stored as parallel arrays.
        # Founders carry standing genetic variation (real populations aren't
        # clones) so selection has raw material to act on from step one.
        def founder(mean, sd, lo, hi):
            return (np.clip(rng.normal(mean, sd, n), lo, hi),
                    np.clip(rng.normal(mean, sd, n), lo, hi))
        self.sp_a, self.sp_b = founder(1.0, 0.20, *TRAIT_BOUNDS["speed"])  # speed
        self.se_a, self.se_b = founder(12.0, 2.5, *TRAIT_BOUNDS["sense"])  # sense
        self.sz_a, self.sz_b = founder(1.0, 0.25, *TRAIT_BOUNDS["size"])   # size

        self.pos   = rng.random((n, 2)) * WORLD
        self.energy = np.full(n, 35.0)
        self.age    = rng.integers(0, MATURITY * 2, n).astype(float)
        self.sex    = rng.integers(0, 2, n)

        # Food patches (cluster centers that slowly drift).
        self.patch = rng.random((N_PATCHES, 2)) * WORLD
        self.food  = self._spawn_food(120)

        self.t = 0
        self.births = 0
        self.deaths = 0
        # History (sampled each step).
        self.h_t, self.h_pop, self.h_food = [], [], []
        self.h_speed, self.h_sense, self.h_size, self.h_temp = [], [], [], []
        # Realized-heritability instrumentation: a rolling buffer of
        # (mid-parent, offspring) body-SIZE phenotypes. The slope of offspring on
        # mid-parent is the narrow-sense heritability h^2 (Galton's regression;
        # Falconer & Mackay 1996). Compare with quant_genetics.py, where h^2 is
        # set explicitly via an environmental-variance term.
        self._mp_size, self._off_size = [], []   # parent-offspring pairs
        self.h_h2 = []                            # realized h^2 over time

    # --- expressed (phenotype) traits = mean of the two alleles ---
    @property
    def speed(self): return 0.5 * (self.sp_a + self.sp_b)
    @property
    def sense(self): return 0.5 * (self.se_a + self.se_b)
    @property
    def size(self):  return 0.5 * (self.sz_a + self.sz_b)

    def temperature(self):
        # +1 = peak warm, -1 = peak cold.
        return np.sin(2 * np.pi * self.t / CLIMATE_PERIOD)

    # ------------------------------------------------------------------
    def _spawn_food(self, k):
        k = int(k)
        if k <= 0:
            return np.empty((0, 2))
        which = rng.integers(0, N_PATCHES, k)
        pts = self.patch[which] + rng.normal(0, PATCH_SPREAD, (k, 2))
        return np.clip(pts, 0, WORLD)

    def _regen_food(self):
        # Patches drift; food is richer in warm seasons.
        self.patch = np.clip(
            self.patch + rng.normal(0, PATCH_DRIFT, self.patch.shape), 0, WORLD)
        season = 0.6 + 0.4 * (0.5 * (self.temperature() + 1.0))  # 0.6..1.0
        want = REGEN_BASE * season
        add = int(want) + (1 if rng.random() < (want - int(want)) else 0)
        room = FOOD_CAP - len(self.food)
        add = max(0, min(add, room))
        if add:
            self.food = np.vstack([self.food, self._spawn_food(add)])

    # ------------------------------------------------------------------
    def step(self):
        n = len(self.pos)
        if n == 0:
            self.t += 1
            self._record()
            return

        size = self.size
        speed = self.speed
        sense = self.sense

        # --- 1. perceive & move toward nearest sensed food -------------
        if len(self.food):
            diff = self.food[None, :, :] - self.pos[:, None, :]   # n x F x 2
            dist = np.sqrt((diff ** 2).sum(axis=2))               # n x F
            j = np.argmin(dist, axis=1)
            mind = dist[np.arange(n), j]
            target = self.food[j]
            dirv = target - self.pos
            norm = np.linalg.norm(dirv, axis=1, keepdims=True) + 1e-9
            dirv = dirv / norm
            sensed = mind <= sense
        else:
            sensed = np.zeros(n, dtype=bool)
            dirv = np.zeros((n, 2))

        # Unsensed creatures wander randomly.
        ang = rng.random(n) * 2 * np.pi
        wander = np.c_[np.cos(ang), np.sin(ang)]
        move = np.where(sensed[:, None], dirv, wander) * speed[:, None]
        self.pos = np.clip(self.pos + move, 0, WORLD)

        # --- 2. eat (each pellet goes to its nearest close creature) ----
        if len(self.food):
            diff = self.food[None, :, :] - self.pos[:, None, :]
            dist = np.sqrt((diff ** 2).sum(axis=2))               # n x F
            ci = np.argmin(dist, axis=0)                          # F
            mind = dist[ci, np.arange(len(self.food))]
            radius = 1.5 + size[ci]
            eaten = mind <= radius
            if eaten.any():
                np.add.at(self.energy, ci[eaten], E_FOOD)
                self.food = self.food[~eaten]

        # --- 3. metabolism + clamp to storage capacity -----------------
        cost = BASE_COST + MOVE_K * size**3 * speed**2 + SENSE_K * sense
        self.energy -= cost
        self.energy = np.minimum(self.energy, e_max(size))
        self.age += 1.0

        # --- 4. probabilistic mortality --------------------------------
        temp = self.temperature()
        p_age = AGE_MORT_A * np.exp(self.age / AGE_MORT_TAU)
        cold_severity = max(0.0, -temp - 0.1)                    # 0 unless cold
        p_cold = COLD_K * cold_severity * np.maximum(0.0, COLD_OPT_SIZE - size)
        # Low energy sharply raises risk; empty tank is fatal.
        low = np.clip(1.0 - self.energy / 15.0, 0.0, 1.0)
        p_starve = 0.035 * low**2
        p_death = 1.0 - (1 - p_age) * (1 - p_cold) * (1 - BASE_MORT) * (1 - p_starve)
        dead = (rng.random(n) < p_death) | (self.energy <= 0) | (self.age > MAX_AGE)
        self.deaths += int(dead.sum())
        self._keep(~dead)

        # --- 5. sexual reproduction ------------------------------------
        self._reproduce()

        # --- 6. environment update -------------------------------------
        self._regen_food()
        self.t += 1
        self._record()

    # ------------------------------------------------------------------
    def _reproduce(self):
        n = len(self.pos)
        if n < 2 or n >= POP_CAP:
            return
        size = self.size
        cap = e_max(size)
        eligible = (self.age >= MATURITY) & (self.energy >= REPRO_FRAC * cap)
        fem = np.where(eligible & (self.sex == FEMALE))[0]
        mal = np.where(eligible & (self.sex == MALE))[0]
        if len(fem) == 0 or len(mal) == 0:
            return

        # Match each eligible female to her nearest eligible male.
        d = np.linalg.norm(self.pos[fem][:, None, :] - self.pos[mal][None, :, :],
                           axis=2)
        nearest = np.argmin(d, axis=1)
        mind = d[np.arange(len(fem)), nearest]

        # Density-dependent fecundity (logistic brake): as the population nears
        # its carrying capacity, breeding tapers off. This damps the boom-bust
        # cycle into a stable oscillation -- a real ecological negative feedback.
        # (Creatures must ALSO be well-fed to breed, via the energy test above,
        # so starvation still matters; this just stops runaway overshoot.)
        p_eff = P_MATE * max(0.0, 1.0 - len(self.pos) / CARRYING)

        moms, dads = [], []
        for fi, mi_idx, dd in zip(fem, nearest, mind):
            if dd <= MATE_RADIUS and rng.random() < p_eff:
                moms.append(fi)
                dads.append(mal[mi_idx])
        if not moms:
            return

        moms = np.array(moms); dads = np.array(dads)
        # Avoid one mother breeding twice in a single step.
        _, uniq = np.unique(moms, return_index=True)
        moms, dads = moms[uniq], dads[uniq]

        self._make_children(moms, dads)

    def _make_children(self, moms, dads):
        k = len(moms)

        def inherit(a_arr, b_arr, parents, lo, hi):
            # Pick one of the parent's two alleles at random, then mutate.
            pick_a = rng.random(len(parents)) < 0.5
            allele = np.where(pick_a, a_arr[parents], b_arr[parents])
            allele = allele * rng.normal(1.0, MUT, len(parents))
            return np.clip(allele, lo, hi)

        lo_s, hi_s = TRAIT_BOUNDS["speed"]
        lo_n, hi_n = TRAIT_BOUNDS["sense"]
        lo_z, hi_z = TRAIT_BOUNDS["size"]

        c_sp_a = inherit(self.sp_a, self.sp_b, moms, lo_s, hi_s)
        c_sp_b = inherit(self.sp_a, self.sp_b, dads, lo_s, hi_s)
        c_se_a = inherit(self.se_a, self.se_b, moms, lo_n, hi_n)
        c_se_b = inherit(self.se_a, self.se_b, dads, lo_n, hi_n)
        c_sz_a = inherit(self.sz_a, self.sz_b, moms, lo_z, hi_z)
        c_sz_b = inherit(self.sz_a, self.sz_b, dads, lo_z, hi_z)

        # Record (mid-parent, offspring) SIZE phenotypes for the realized-h^2
        # regression. Mid-parent = average of the two parents' expressed size;
        # offspring = average of its two inherited size alleles.
        mom_size = 0.5 * (self.sz_a[moms] + self.sz_b[moms])
        dad_size = 0.5 * (self.sz_a[dads] + self.sz_b[dads])
        self._mp_size.extend(0.5 * (mom_size + dad_size))
        self._off_size.extend(0.5 * (c_sz_a + c_sz_b))
        # Keep only the most recent pairs (a moving window).
        if len(self._mp_size) > HERIT_WINDOW:
            self._mp_size = self._mp_size[-HERIT_WINDOW:]
            self._off_size = self._off_size[-HERIT_WINDOW:]

        # Parents pay the energetic cost of reproduction.
        self.energy[moms] -= (REPRO_E_FEM + E_START)
        self.energy[dads] -= REPRO_E_MAL

        child_pos = np.clip(self.pos[moms] + rng.normal(0, 2.0, (k, 2)), 0, WORLD)

        # Append the new generation.
        self.sp_a = np.concatenate([self.sp_a, c_sp_a])
        self.sp_b = np.concatenate([self.sp_b, c_sp_b])
        self.se_a = np.concatenate([self.se_a, c_se_a])
        self.se_b = np.concatenate([self.se_b, c_se_b])
        self.sz_a = np.concatenate([self.sz_a, c_sz_a])
        self.sz_b = np.concatenate([self.sz_b, c_sz_b])
        self.pos = np.vstack([self.pos, child_pos])
        self.energy = np.concatenate([self.energy, np.full(k, E_START)])
        self.age = np.concatenate([self.age, np.zeros(k)])
        self.sex = np.concatenate([self.sex, rng.integers(0, 2, k)])
        self.births += k

    def realized_heritability(self):
        """Narrow-sense heritability h^2 estimated as the slope of the
        offspring-on-mid-parent regression over the recent breeding window.
        Returns np.nan until enough variable pairs have accumulated."""
        if len(self._mp_size) < HERIT_MIN_PAIRS:
            return np.nan
        mp = np.asarray(self._mp_size)
        off = np.asarray(self._off_size)
        var_mp = np.var(mp)
        if var_mp < 1e-9:
            return np.nan
        # slope = Cov(mid-parent, offspring) / Var(mid-parent) = h^2
        return float(np.cov(mp, off, bias=True)[0, 1] / var_mp)

    def _keep(self, mask):
        for name in ("sp_a", "sp_b", "se_a", "se_b", "sz_a", "sz_b",
                     "energy", "age", "sex"):
            setattr(self, name, getattr(self, name)[mask])
        self.pos = self.pos[mask]

    def _record(self):
        self.h_t.append(self.t)
        n = len(self.pos)
        self.h_pop.append(n)
        self.h_food.append(len(self.food))
        self.h_temp.append(self.temperature())
        if n:
            self.h_speed.append(self.speed.mean())
            self.h_sense.append(self.sense.mean())
            self.h_size.append(self.size.mean())
        else:
            self.h_speed.append(np.nan)
            self.h_sense.append(np.nan)
            self.h_size.append(np.nan)
        self.h_h2.append(self.realized_heritability())


# ----------------------------------------------------------------------
# Visualisation
# ----------------------------------------------------------------------
sim = Sim()
STEPS_PER_FRAME = 2

fig = plt.figure(figsize=(14.5, 8))
fig.canvas.manager.set_window_title("Natural Selection Simulator - Realistic Edition")
gs = fig.add_gridspec(3, 2, width_ratios=[1.3, 1.0], hspace=0.6, wspace=0.2)

ax_world  = fig.add_subplot(gs[:, 0])
ax_pop    = fig.add_subplot(gs[0, 1])
ax_traits = fig.add_subplot(gs[1, 1])
ax_hist   = fig.add_subplot(gs[2, 1])

ax_world.set_xlim(0, WORLD); ax_world.set_ylim(0, WORLD)
ax_world.set_aspect("equal"); ax_world.set_facecolor("#0d1b2a")
ax_world.set_xticks([]); ax_world.set_yticks([])
food_scat = ax_world.scatter([], [], s=14, c="#7CFC00", marker="s")
fem_scat  = ax_world.scatter([], [], s=40, c=[], cmap="autumn", marker="o",
                             vmin=0.3, vmax=3.0, edgecolors="white", linewidths=0.4)
mal_scat  = ax_world.scatter([], [], s=40, c=[], cmap="autumn", marker="^",
                             vmin=0.3, vmax=3.0, edgecolors="cyan", linewidths=0.5)
world_title = ax_world.set_title("")
ax_world.scatter([], [], c="k", marker="o", edgecolors="white", label="female")
ax_world.scatter([], [], c="k", marker="^", edgecolors="cyan", label="male")
ax_world.scatter([], [], c="#7CFC00", marker="s", label="food")
ax_world.legend(loc="upper right", fontsize=7, facecolor="#1b263b",
                labelcolor="white", framealpha=0.6)
cbar = fig.colorbar(fem_scat, ax=ax_world, fraction=0.046, pad=0.02)
cbar.set_label("body size (color)")

ax_pop.set_title("Population & food over time"); ax_pop.set_xlabel("time")
(line_pop,)  = ax_pop.plot([], [], color="#2a9d8f", label="population")
(line_food,) = ax_pop.plot([], [], color="#7CFC00", lw=0.8, alpha=0.7, label="food")
ax_pop.legend(fontsize=8, loc="upper left"); ax_pop.grid(alpha=0.2)

ax_traits.set_title("Mean traits over time"); ax_traits.set_xlabel("time")
(line_speed,) = ax_traits.plot([], [], color="#e63946", label="speed")
(line_sense,) = ax_traits.plot([], [], color="#457b9d", label="sense /10")
(line_size,)  = ax_traits.plot([], [], color="#f4a261", label="size")
# Temperature lives on its own axis so the trait lines keep their own scale.
ax_temp2 = ax_traits.twinx()
ax_temp2.set_ylim(-1.15, 1.15); ax_temp2.set_ylabel("temp", fontsize=8)
ax_temp2.tick_params(labelsize=7)
(line_temp,) = ax_temp2.plot([], [], color="#9d4edd", lw=0.9, alpha=0.45,
                             label="temp (warm+/cold-)")
lines = [line_speed, line_sense, line_size, line_temp]
ax_traits.legend(lines, [l.get_label() for l in lines],
                 fontsize=7, loc="upper left", ncol=2)
ax_traits.grid(alpha=0.2)

ax_hist.set_title("Current body-size distribution"); ax_hist.set_xlabel("size")

stats_text = fig.text(0.015, 0.015, "", fontsize=8.5, family="monospace",
                      va="bottom", color="#222222")


def draw():
    food_scat.set_offsets(sim.food if len(sim.food) else np.empty((0, 2)))
    fem = sim.sex == FEMALE
    mal = sim.sex == MALE
    size = sim.size
    if fem.any():
        fem_scat.set_offsets(sim.pos[fem]); fem_scat.set_array(size[fem])
        fem_scat.set_sizes(25 + size[fem] * 35)
    else:
        fem_scat.set_offsets(np.empty((0, 2)))
    if mal.any():
        mal_scat.set_offsets(sim.pos[mal]); mal_scat.set_array(size[mal])
        mal_scat.set_sizes(25 + size[mal] * 35)
    else:
        mal_scat.set_offsets(np.empty((0, 2)))

    temp = sim.temperature()
    climate = "WARM (food-rich)" if temp > 0.1 else ("COLD (harsh)" if temp < -0.1 else "mild")
    world_title.set_text(
        f"t={sim.t}  |  pop {len(sim.pos)}  |  food {len(sim.food)}  |  "
        f"climate: {climate}  (temp {temp:+.2f})")

    line_pop.set_data(sim.h_t, sim.h_pop)
    line_food.set_data(sim.h_t, sim.h_food)
    ax_pop.relim(); ax_pop.autoscale_view()

    line_speed.set_data(sim.h_t, sim.h_speed)
    line_sense.set_data(sim.h_t, np.array(sim.h_sense) / 10.0)
    line_size.set_data(sim.h_t, sim.h_size)
    line_temp.set_data(sim.h_t, sim.h_temp)
    ax_traits.relim(); ax_traits.autoscale_view()

    ax_hist.clear()
    ax_hist.set_title("Current body-size distribution"); ax_hist.set_xlabel("size")
    if len(size):
        ax_hist.hist(size, bins=14, color="#f4a261", edgecolor="white", alpha=0.85)
        ax_hist.axvline(COLD_OPT_SIZE, color="#9d4edd", ls="--", lw=1,
                        label="cold-survival size")
        ax_hist.legend(fontsize=7)

    if len(size):
        h2 = sim.realized_heritability()
        h2_str = f"{h2:4.2f}" if h2 == h2 else " -- "   # NaN check
        txt = (f"LIVE NUMBERS   t {sim.t:>5}   pop {len(sim.pos):>3}   "
               f"food {len(sim.food):>3}   births {sim.births}  deaths {sim.deaths}\n"
               f"  speed mean {sim.speed.mean():5.2f}   sense mean {sim.sense.mean():5.2f}   "
               f"size mean {size.mean():5.2f}   realized h²(size) {h2_str}\n"
               f"  females {int((sim.sex==FEMALE).sum()):>3}   males {int((sim.sex==MALE).sum()):>3}   "
               f"mean age {sim.age.mean():5.1f}   max age {sim.age.max():5.0f}")
        stats_text.set_text(txt)


def update(_frame):
    for _ in range(STEPS_PER_FRAME):
        sim.step()
        if len(sim.pos) == 0:
            print(f"\nExtinction at t={sim.t}.")
            ani.event_source.stop()
            break
    draw()
    return ()


ani = FuncAnimation(fig, update, interval=25, blit=False, cache_frame_data=False)

if __name__ == "__main__":
    print("Natural Selection Simulator (Realistic Edition) - close window to stop.\n")
    plt.show()
