"""
EVOLUTION YOU CAN WATCH  -  Ecosystem Edition
=============================================

This program is not a cartoon and not a pre-written story. Every creature on
screen follows three dead-simple rules, and NOBODY steers it:

  1. INHERIT  - babies look like their parents...
  2. VARY     - ...but with tiny RANDOM copying mistakes (mutations).
  3. SELECT   - whoever survives long enough gets to breed. The rest don't.

That's the whole engine. Here is the part people most often miss:

      The mutations are RANDOM.   But SURVIVAL is NOT random.

A creature born a little faster isn't "trying" to be better and didn't plan
anything -- it just happens to escape the predator, eat more, and leave more
babies. Repeat that filter for thousands of generations and the whole
population changes. That filter is called NATURAL SELECTION. No designer is
required; inheritance + random variation + a non-random filter is enough.

This edition adds three things you can literally watch happen, each labelled
with its plain-English meaning AND its real scientific name:

  * PREDATOR vs PREY ARMS RACE  (coevolution)
        Hunters get faster -> prey that are faster escape -> prey get faster
        -> hunters get faster... neither side "wins", they chase each other.

  * TWO COMPETING SPECIES THAT COEXIST  (niches / competitive exclusion)
        Two kinds of prey, each specialised on its own food (grass vs shrubs),
        and each suited to its own climate (one loves warm, one loves cold).
        Because they use different resources, neither can starve the other out
        -- this is WHY competing species evolve to differ instead of one simply
        wiping out the other.

  * MASS EXTINCTION  (population bottleneck / founder effect)
        Every so often a catastrophe kills most life AT RANDOM. The handful of
        lucky survivors -- not the "best", just the lucky -- reseed everything,
        and evolution takes a new path. Real history (asteroids, ice ages) did
        exactly this.

PLUS you can now:

  * SEE THE FAMILY TREE  (common descent)
        Every creature belongs to a "family line" tracing back to one ancestor.
        Watch lines die out until all survivors descend from just a few -- and
        watch a mass extinction prune the tree of life in a single instant.

  * TURN EACH FEATURE ON/OFF and demo them one at a time (keys below).

  * AUTO-SAVE A MOVIE: whenever a mass extinction strikes, the recent run is
    written to a .gif (and .mp4 if your system can) in the "recordings" folder.

LIVE CONTROLS  (click the window first, then press a key):
  p = predators on/off     c = climate on/off      x = extinctions on/off
  t = 2nd species on/off    m = mutation on/off      s = save a clip now
  spacebar = pause / resume

THE SCIENCE (and how to TEST it yourself):
  This is a falsifiable MODEL, not a pre-scripted movie. Each toggle is a
  controlled experiment -- change ONE thing, hold the rest constant, and watch
  the graphs. (That "hold everything else constant" is exactly the control
  group of the scientific method -- Biology 2e, Sec 1.1.) Try:
    * press m (mutation OFF)  -> predict: traits can only reshuffle the alleles
      that ALREADY exist, then plateau -- they can't keep climbing, because
      mutation is the only source of NEW variation (Sec 18.1 & 19.3).
    * press p (predators OFF) -> predict: the prey-speed arms race stalls
      (directional selection / coevolution, Sec 19.3 & 45.6).
    * press c (climate OFF)   -> predict: the two-species see-saw flattens;
      a trait's value depends on the current environment (Sec 18.1).
    * watch an extinction     -> the family-line count collapses (the
      bottleneck effect, Sec 19.2).
  Every mechanism is mapped to a real textbook -- Biology 2e (OpenStax) -- with
  section numbers in  docs/SCIENTIFIC_BASIS.md, which also states honestly what
  this model does NOT claim (it does not explain the ORIGIN of life, and it does
  not show brand-new species forming).

Run:  python evolution_ecosystem.py     (close the window to stop)

References (full bibliography in REFERENCES.bib / docs/REFERENCES.md):
  * Hardin, G. (1960). The competitive exclusion principle. Science 131, 1292.
  * MacArthur, R. & Levins, R. (1967). The limiting similarity ... of
    coexisting species. Am. Nat. 101(921), 377-385.  -> resource partitioning.
  * Gotelli, N.J. (2008). A Primer of Ecology (4th ed.). Sinauer.
  * Grimm, V. et al. (2006). A standard protocol for describing individual-based
    and agent-based models. Ecological Modelling 198, 115-126.
Maps to OpenStax Biology 2e Sections 19.2, 45.4, and 45.6.
"""

import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

# ======================================================================
# PARAMETERS  (every knob lives here, grouped and commented)
# ======================================================================
WORLD          = 110.0
SEED           = 5
rng = np.random.default_rng(SEED)

# ----------------------------------------------------------------------
# FEATURE TOGGLES  (these are the startup defaults; flip them LIVE with the
# keyboard keys listed in the header to demo each feature one at a time)
# ----------------------------------------------------------------------
ENABLE_PREDATORS   = True
ENABLE_TWO_SPECIES = True
ENABLE_CLIMATE     = True
ENABLE_EXTINCTIONS = True
ENABLE_MUTATION    = True    # turn OFF to watch evolution freeze in place

# --- auto-recording (a clip is saved on every mass extinction) ---
RECORD_DIR     = "recordings"
CAPTURE_EVERY  = 5      # store 1 of every N animation frames
MAX_FRAMES     = 420    # rolling buffer length (bounds memory use)
FRAME_STRIDE   = 3      # pixel downsample factor for stored frames
SAVE_MP4       = True   # also try .mp4 (needs imageio+ffmpeg); .gif always works

# --- plants: TWO food types, one per prey species (resource partitioning).
# Grazers eat GRASS, Browsers eat SHRUBS. Because each species has its OWN
# food, neither can starve the other out. This is the textbook reason real
# competing species coexist instead of one wiping out the other: they evolve
# to use different resources (the competitive-exclusion principle / niches).
FOOD_CAP       = 260        # capacity PER food type
REGEN_BASE     = 17.0       # new plants per step, PER food type
N_PATCHES      = 4          # patches per food type
PATCH_SPREAD   = 13.0
PATCH_DRIFT    = 0.6
E_FOOD         = 30.0
FOOD_COLOR     = {0: "#7CFC00", 1: "#c8a24a"}   # grass=green, shrubs=tan
FOOD_NAME      = {0: "grass", 1: "shrubs"}
CLIMATE_PERIOD = 850.0      # steps for one warm->cold->warm cycle

# --- prey shared biology ---
BASE_COST      = 0.35
MOVE_K         = 0.30       # movement cost weight: size^3 * speed^2
SENSE_K        = 0.016
E_START        = 26.0
MATURITY       = 25
MAX_AGE        = 650
AGE_MORT_A     = 2.0e-4
AGE_MORT_TAU   = 85.0
BASE_MORT      = 4.0e-4
SEASON_K       = 0.007      # how deadly the "wrong" season is for a species
MATE_RADIUS    = 14.0
P_MATE         = 0.40
CARRYING_PREY  = 170        # per-species breeding brake (backstop)
REPRO_E        = 22.0
REPRO_FRAC     = 0.45
MUT            = 0.06
TRAIT_BOUNDS   = {"speed": (0.2, 7.0), "sense": (2.0, 45.0), "size": (0.3, 4.0)}

def prey_emax(size):
    return 55.0 + 38.0 * size

# Two prey species that are IDENTICAL except for which climate they tolerate.
# This is what lets them coexist: each one peaks in its own season and gets
# knocked back in the other's, so they take turns at the shared food and
# neither can wipe the other out (coexistence through a changing environment).
#   spec 0 = GRAZERS  : love warmth, suffer in the cold
#   spec 1 = BROWSERS : love the cold, suffer in the heat
SPEC_NAME      = {0: "Grazers", 1: "Browsers"}
SPEC_COLD      = {0: 1.40, 1: 0.25}   # death multiplier during COLD spells
SPEC_HEAT      = {0: 0.25, 1: 1.40}   # death multiplier during WARM spells
SPEC_COLOR     = {0: "#ff8c1a", 1: "#28c2ff"}

# --- predators (hunt prey of both species) ---
PRED_START     = 5
P_BASE_COST    = 0.8
P_MOVE_K       = 0.26
P_SENSE_K      = 0.020
E_PREY         = 30.0       # energy a predator gains per prey eaten
P_MATURITY     = 45
P_MAX_AGE      = 700
P_AGE_A        = 2.0e-4
P_AGE_TAU      = 90.0
P_BASE_MORT    = 6.0e-4
P_STARVE_K     = 0.05
CATCH_R        = 2.2        # how close a predator must get to strike
P_MATE_RADIUS  = 13.0
P_MATE         = 0.30
CARRYING_PRED  = 22
P_REPRO_E      = 38.0
P_REPRO_FRAC   = 0.6

def pred_emax(size):
    return 95.0 + 42.0 * size

# --- mass extinction events ---
EXT_FIRST      = 4000       # first catastrophe
EXT_INTERVAL   = 3500       # then every this many steps
EXT_KILL       = 0.62       # fraction of ALL animals killed (at random)
EXT_FLOOR_PREY = 16         # never drop a species below this if it has more
EXT_FLOOR_PRED = 4
WINTER_LEN     = 100        # "impact winter": reduced food after a catastrophe

STEPS_PER_FRAME = 2


# ======================================================================
# helpers for dict-of-arrays "populations"
# ======================================================================
PREY_KEYS = ["sp_a", "sp_b", "se_a", "se_b", "sz_a", "sz_b",
             "pos", "energy", "age", "sex", "spec", "line"]
PRED_KEYS = ["sp_a", "sp_b", "se_a", "se_b", "sz_a", "sz_b",
             "pos", "energy", "age", "sex"]


def speed_of(d):  return 0.5 * (d["sp_a"] + d["sp_b"])
def sense_of(d):  return 0.5 * (d["se_a"] + d["se_b"])
def size_of(d):   return 0.5 * (d["sz_a"] + d["sz_b"])
def count(d):     return len(d["energy"])


def keep(d, keys, mask):
    for k in keys:
        d[k] = d[k][mask]


def cdist(a, b):
    """Pairwise Euclidean distance, rows=a, cols=b."""
    diff = a[:, None, :] - b[None, :, :]
    return np.sqrt((diff ** 2).sum(axis=2))


def founder_alleles(n, mean, sd, lo, hi):
    return (np.clip(rng.normal(mean, sd, n), lo, hi),
            np.clip(rng.normal(mean, sd, n), lo, hi))


# ======================================================================
# Simulation
# ======================================================================
class Sim:
    def __init__(self):
        self.t = 0
        self.winter = 0
        self.ext_times = []
        self.last_event = ""      # for the narrator
        self.event_until = 0

        # --- prey founders: each individual starts its own family line ---
        n0, n1 = (45, 45) if ENABLE_TWO_SPECIES else (70, 0)
        n = n0 + n1
        sp_a, sp_b = founder_alleles(n, 1.0, 0.18, *TRAIT_BOUNDS["speed"])
        se_a, se_b = founder_alleles(n, 12.0, 2.5, *TRAIT_BOUNDS["sense"])
        sz_a, sz_b = founder_alleles(n, 1.0, 0.22, *TRAIT_BOUNDS["size"])
        self.prey = dict(
            sp_a=sp_a, sp_b=sp_b, se_a=se_a, se_b=se_b, sz_a=sz_a, sz_b=sz_b,
            pos=rng.random((n, 2)) * WORLD,
            energy=np.full(n, 35.0),
            age=rng.integers(0, MATURITY * 2, n).astype(float),
            sex=rng.integers(0, 2, n),
            spec=np.concatenate([np.zeros(n0, int), np.ones(n1, int)]),
            line=np.arange(n),
        )
        self.n_founders = n          # founder family lines are ids 0..n-1
        self.next_line = n           # next fresh family-line id (for immigrants)

        # --- predators ---
        m = PRED_START if ENABLE_PREDATORS else 0
        psp_a, psp_b = founder_alleles(m, 1.2, 0.2, *TRAIT_BOUNDS["speed"])
        pse_a, pse_b = founder_alleles(m, 15.0, 2.5, *TRAIT_BOUNDS["sense"])
        psz_a, psz_b = founder_alleles(m, 1.4, 0.2, *TRAIT_BOUNDS["size"])
        self.pred = dict(
            sp_a=psp_a, sp_b=psp_b, se_a=pse_a, se_b=pse_b, sz_a=psz_a, sz_b=psz_b,
            pos=rng.random((m, 2)) * WORLD,
            energy=np.full(m, 60.0),
            age=rng.integers(0, P_MATURITY, m).astype(float),
            sex=rng.integers(0, 2, m),
        )

        self.patches = {sp: rng.random((N_PATCHES, 2)) * WORLD for sp in (0, 1)}
        self.foods = {sp: self._spawn_food(sp, 90) for sp in (0, 1)}

        # counters / history
        self.killed_by_pred = 0
        self.save_request = None
        self.h_t, self.h_food, self.h_temp = [], [], []
        self.h_graz, self.h_brow, self.h_pred = [], [], []
        self.h_vg, self.h_vb, self.h_vp = [], [], []      # mean speeds
        self.h_nlines, self.h_orig = [], []               # family-line counts

    # ------------------------------------------------------------------
    def temperature(self):
        if not ENABLE_CLIMATE:
            return 0.0
        return np.sin(2 * np.pi * self.t / CLIMATE_PERIOD)

    def _spawn_food(self, spec, k):
        k = int(k)
        if k <= 0:
            return np.empty((0, 2))
        which = rng.integers(0, N_PATCHES, k)
        pts = self.patches[spec][which] + rng.normal(0, PATCH_SPREAD, (k, 2))
        return np.clip(pts, 0, WORLD)

    def _regen_food(self):
        regen = REGEN_BASE * (0.4 if self.winter > 0 else 1.0)
        for sp in (0, 1):
            self.patches[sp] = np.clip(
                self.patches[sp] + rng.normal(0, PATCH_DRIFT, self.patches[sp].shape),
                0, WORLD)
            want = regen
            add = int(want) + (1 if rng.random() < (want - int(want)) else 0)
            add = max(0, min(add, FOOD_CAP - len(self.foods[sp])))
            if add:
                self.foods[sp] = np.vstack([self.foods[sp], self._spawn_food(sp, add)])
        if self.winter > 0:
            self.winter -= 1

    # ------------------------------------------------------------------
    def step(self):
        self.t += 1
        temp = self.temperature()
        self._prey_turn(temp)
        if ENABLE_PREDATORS:
            self._pred_turn()
        self._reproduce_prey()
        if ENABLE_PREDATORS:
            self._reproduce_pred()
        if (ENABLE_EXTINCTIONS and self.t >= EXT_FIRST
                and (self.t - EXT_FIRST) % EXT_INTERVAL == 0):
            self._mass_extinction()
        self._rescue()
        self._regen_food()
        self._record()

    # ------------------------------------------------------------------
    def _prey_turn(self, temp):
        P = self.prey
        n = count(P)
        if n == 0:
            return
        speed, sense, size = speed_of(P), sense_of(P), size_of(P)

        # Flee from the nearest predator we can sense; else head to food.
        if count(self.pred):
            dpp = cdist(P["pos"], self.pred["pos"])
            jpred = np.argmin(dpp, axis=1)
            dpred = dpp[np.arange(n), jpred]
            flee = dpred <= sense
            flee_dir = P["pos"] - self.pred["pos"][jpred]
            flee_dir /= (np.linalg.norm(flee_dir, axis=1, keepdims=True) + 1e-9)
        else:
            flee = np.zeros(n, bool)
            flee_dir = np.zeros((n, 2))

        # Head toward the nearest food OF MY OWN TYPE (grazers->grass, etc.).
        food_dir = np.zeros((n, 2))
        sensed_food = np.zeros(n, bool)
        for sp in (0, 1):
            fd = self.foods[sp]
            m = P["spec"] == sp
            if len(fd) == 0 or not m.any():
                continue
            sub = P["pos"][m]
            d = cdist(sub, fd)
            jf = np.argmin(d, axis=1)
            df = d[np.arange(len(sub)), jf]
            dirs = fd[jf] - sub
            dirs /= (np.linalg.norm(dirs, axis=1, keepdims=True) + 1e-9)
            food_dir[m] = dirs
            sensed_food[m] = df <= sense[m]

        ang = rng.random(n) * 2 * np.pi
        wander = np.c_[np.cos(ang), np.sin(ang)]
        direction = np.where(flee[:, None], flee_dir,
                             np.where(sensed_food[:, None], food_dir, wander))
        P["pos"] = np.clip(P["pos"] + direction * speed[:, None], 0, WORLD)

        # Eat: each pellet goes to its nearest close prey of the matching type.
        for sp in (0, 1):
            fd = self.foods[sp]
            idx = np.where(P["spec"] == sp)[0]
            if len(fd) == 0 or len(idx) == 0:
                continue
            d = cdist(P["pos"][idx], fd)
            ci = np.argmin(d, axis=0)
            mind = d[ci, np.arange(len(fd))]
            eaten = mind <= (1.5 + size[idx][ci])
            if eaten.any():
                np.add.at(P["energy"], idx[ci[eaten]], E_FOOD)
                self.foods[sp] = fd[~eaten]

        # Metabolism, aging.
        cost = BASE_COST + MOVE_K * size**3 * speed**2 + SENSE_K * sense
        P["energy"] = np.minimum(P["energy"] - cost, prey_emax(size))
        P["age"] += 1.0

        # Probabilistic mortality. Seasonal stress is the key: each species dies
        # fast in the climate it can't handle (cold for Grazers, heat for
        # Browsers) and barely at all in the one it loves.
        if ENABLE_TWO_SPECIES:
            cold_mult = np.array([SPEC_COLD[s] for s in P["spec"]])
            heat_mult = np.array([SPEC_HEAT[s] for s in P["spec"]])
        else:
            cold_mult = np.full(n, 0.6)   # lone species is a climate generalist
            heat_mult = np.full(n, 0.6)
        cold_sev = max(0.0, -temp - 0.1)
        heat_sev = max(0.0, temp - 0.1)
        p_season = SEASON_K * (cold_sev * cold_mult + heat_sev * heat_mult)
        p_age = AGE_MORT_A * np.exp(P["age"] / AGE_MORT_TAU)
        low = np.clip(1.0 - P["energy"] / 15.0, 0.0, 1.0)
        p_starve = 0.035 * low**2
        p_death = 1 - (1 - p_age) * (1 - p_season) * (1 - BASE_MORT) * (1 - p_starve)
        dead = (rng.random(n) < p_death) | (P["energy"] <= 0) | (P["age"] > MAX_AGE)
        keep(P, PREY_KEYS, ~dead)

    # ------------------------------------------------------------------
    def _pred_turn(self):
        Q = self.pred
        m = count(Q)
        if m == 0:
            return
        pspeed, psense, psize = speed_of(Q), sense_of(Q), size_of(Q)

        # Move toward nearest prey we can sense.
        if count(self.prey):
            dqp = cdist(Q["pos"], self.prey["pos"])
            j = np.argmin(dqp, axis=1)
            dmin = dqp[np.arange(m), j]
            hunt = dmin <= psense
            hdir = self.prey["pos"][j] - Q["pos"]
            hdir /= (np.linalg.norm(hdir, axis=1, keepdims=True) + 1e-9)
        else:
            hunt = np.zeros(m, bool)
            hdir = np.zeros((m, 2))
        ang = rng.random(m) * 2 * np.pi
        wander = np.c_[np.cos(ang), np.sin(ang)]
        direction = np.where(hunt[:, None], hdir, wander)
        Q["pos"] = np.clip(Q["pos"] + direction * pspeed[:, None], 0, WORLD)

        # Strike: each predator may catch its nearest prey within reach. A
        # faster prey is more likely to escape -> this is the selection that
        # drives the predator/prey speed arms race.
        if count(self.prey):
            prey_speed = speed_of(self.prey)
            dqp = cdist(Q["pos"], self.prey["pos"])
            eaten = np.zeros(count(self.prey), bool)
            for i in rng.permutation(m):
                row = dqp[i].copy()
                row[eaten] = np.inf
                j = np.argmin(row)
                if row[j] <= CATCH_R:
                    gap = pspeed[i] - prey_speed[j]
                    p_catch = np.clip(0.28 + 0.22 * gap, 0.04, 0.90)
                    if rng.random() < p_catch:
                        eaten[j] = True
                        Q["energy"][i] = min(Q["energy"][i] + E_PREY,
                                             pred_emax(psize[i]))
            self.killed_by_pred += int(eaten.sum())
            keep(self.prey, PREY_KEYS, ~eaten)

        # Predator metabolism, aging, mortality (starvation bites hard).
        cost = P_BASE_COST + P_MOVE_K * psize**3 * pspeed**2 + P_SENSE_K * psense
        Q["energy"] = np.minimum(Q["energy"] - cost, pred_emax(psize))
        Q["age"] += 1.0
        p_age = P_AGE_A * np.exp(Q["age"] / P_AGE_TAU)
        low = np.clip(1.0 - Q["energy"] / 20.0, 0.0, 1.0)
        p_starve = P_STARVE_K * low**2
        p_death = 1 - (1 - p_age) * (1 - P_BASE_MORT) * (1 - p_starve)
        dead = (rng.random(m) < p_death) | (Q["energy"] <= 0) | (Q["age"] > P_MAX_AGE)
        keep(Q, PRED_KEYS, ~dead)

    # ------------------------------------------------------------------
    def _inherit(self, d, base, parents, lo, hi):
        pick_a = rng.random(len(parents)) < 0.5
        allele = np.where(pick_a, d[base + "_a"][parents], d[base + "_b"][parents])
        mut = MUT if ENABLE_MUTATION else 0.0   # mutation off -> traits frozen
        allele = allele * rng.normal(1.0, mut, len(parents))
        return np.clip(allele, lo, hi)

    def _reproduce_prey(self):
        P = self.prey
        n = count(P)
        if n < 2:
            return
        speed, sense, size = speed_of(P), sense_of(P), size_of(P)
        cap = prey_emax(size)
        adult = (P["age"] >= MATURITY) & (P["energy"] >= REPRO_FRAC * cap)
        moms_all, dads_all = [], []
        for sp in (0, 1):
            nis = (P["spec"] == sp)
            nsp = int(nis.sum())
            if nsp < 2:
                continue
            fem = np.where(adult & nis & (P["sex"] == 0))[0]
            mal = np.where(adult & nis & (P["sex"] == 1))[0]
            if len(fem) == 0 or len(mal) == 0:
                continue
            p_eff = P_MATE * max(0.0, 1.0 - nsp / CARRYING_PREY)
            if p_eff <= 0:
                continue
            d = cdist(P["pos"][fem], P["pos"][mal])
            nn = np.argmin(d, axis=1)
            dd = d[np.arange(len(fem)), nn]
            for fi, mi, dist in zip(fem, nn, dd):
                if dist <= MATE_RADIUS and rng.random() < p_eff:
                    moms_all.append(fi)
                    dads_all.append(mal[mi])
        if not moms_all:
            return
        moms = np.array(moms_all); dads = np.array(dads_all)
        _, uniq = np.unique(moms, return_index=True)
        moms, dads = moms[uniq], dads[uniq]
        self._birth_prey(moms, dads)

    def _birth_prey(self, moms, dads):
        k = len(moms)
        P = self.prey
        bs = TRAIT_BOUNDS
        child = dict(
            sp_a=self._inherit(P, "sp", moms, *bs["speed"]),
            sp_b=self._inherit(P, "sp", dads, *bs["speed"]),
            se_a=self._inherit(P, "se", moms, *bs["sense"]),
            se_b=self._inherit(P, "se", dads, *bs["sense"]),
            sz_a=self._inherit(P, "sz", moms, *bs["size"]),
            sz_b=self._inherit(P, "sz", dads, *bs["size"]),
            pos=np.clip(P["pos"][moms] + rng.normal(0, 2.0, (k, 2)), 0, WORLD),
            energy=np.full(k, E_START),
            age=np.zeros(k),
            sex=rng.integers(0, 2, k),
            spec=P["spec"][moms].copy(),
            line=P["line"][moms].copy(),   # child joins its mother's family line
        )
        P["energy"][moms] -= (REPRO_E + E_START)
        for key in PREY_KEYS:
            P[key] = np.concatenate([P[key], child[key]])

    def _reproduce_pred(self):
        Q = self.pred
        m = count(Q)
        if m < 2 or m >= CARRYING_PRED:
            return
        size = size_of(Q)
        cap = pred_emax(size)
        adult = (Q["age"] >= P_MATURITY) & (Q["energy"] >= P_REPRO_FRAC * cap)
        fem = np.where(adult & (Q["sex"] == 0))[0]
        mal = np.where(adult & (Q["sex"] == 1))[0]
        if len(fem) == 0 or len(mal) == 0:
            return
        p_eff = P_MATE * max(0.0, 1.0 - m / CARRYING_PRED)
        d = cdist(Q["pos"][fem], Q["pos"][mal])
        nn = np.argmin(d, axis=1)
        dd = d[np.arange(len(fem)), nn]
        moms, dads = [], []
        for fi, mi, dist in zip(fem, nn, dd):
            if dist <= P_MATE_RADIUS and rng.random() < p_eff:
                moms.append(fi); dads.append(mal[mi])
        if not moms:
            return
        moms = np.array(moms); dads = np.array(dads)
        _, uniq = np.unique(moms, return_index=True)
        moms, dads = moms[uniq], dads[uniq]
        k = len(moms)
        bs = TRAIT_BOUNDS
        child = dict(
            sp_a=self._inherit(Q, "sp", moms, *bs["speed"]),
            sp_b=self._inherit(Q, "sp", dads, *bs["speed"]),
            se_a=self._inherit(Q, "se", moms, *bs["sense"]),
            se_b=self._inherit(Q, "se", dads, *bs["sense"]),
            sz_a=self._inherit(Q, "sz", moms, *bs["size"]),
            sz_b=self._inherit(Q, "sz", dads, *bs["size"]),
            pos=np.clip(Q["pos"][moms] + rng.normal(0, 2.0, (k, 2)), 0, WORLD),
            energy=np.full(k, E_START + 6),
            age=np.zeros(k),
            sex=rng.integers(0, 2, k),
        )
        Q["energy"][moms] -= (P_REPRO_E + E_START)
        for key in PRED_KEYS:
            Q[key] = np.concatenate([Q[key], child[key]])

    # ------------------------------------------------------------------
    def _mass_extinction(self):
        """A catastrophe kills most animals AT RANDOM (not the 'worst' ones)."""
        self.ext_times.append(self.t)
        self.last_event = "extinction"
        self.event_until = self.t + 260
        self.winter = WINTER_LEN
        for sp in (0, 1):
            if len(self.foods[sp]) > 50:
                self.foods[sp] = self.foods[sp][:50]

        # Prey: random cull, but leave a floor of survivors per species.
        P = self.prey
        n = count(P)
        if n:
            survive = rng.random(n) >= EXT_KILL
            for sp in (0, 1):
                idx = np.where(P["spec"] == sp)[0]
                if len(idx) and survive[idx].sum() < min(EXT_FLOOR_PREY, len(idx)):
                    chosen = rng.choice(idx, min(EXT_FLOOR_PREY, len(idx)),
                                        replace=False)
                    survive[chosen] = True
            keep(P, PREY_KEYS, survive)

        # Predators: same idea.
        Q = self.pred
        m = count(Q)
        if m:
            survive = rng.random(m) >= EXT_KILL
            if survive.sum() < min(EXT_FLOOR_PRED, m):
                chosen = rng.choice(m, min(EXT_FLOOR_PRED, m), replace=False)
                survive[chosen] = True
            keep(Q, PRED_KEYS, survive)

        # Ask the viewer layer to dump the recorded clip of the run so far.
        self.save_request = f"extinction{len(self.ext_times)}_t{self.t}"
        print(f"  >>> MASS EXTINCTION at t={self.t}: "
              f"prey {count(self.prey)} left, predators {count(self.pred)} left. "
              f"(saving clip)")

    def _imm_alleles(self, d, base, k, src, mean, sd, lo, hi):
        """Immigrant alleles: copy from local survivors if any (so we don't
        erase evolved traits), otherwise seed fresh founders from outside."""
        if src is not None and len(src):
            pick = rng.choice(src, k)
            a = np.clip(d[base + "_a"][pick] * rng.normal(1, MUT, k), lo, hi)
            b = np.clip(d[base + "_b"][pick] * rng.normal(1, MUT, k), lo, hi)
            return a, b
        return founder_alleles(k, mean, sd, lo, hi)

    # -- low-level group builders (shared by rescue and the keyboard toggles) --
    def _append_prey(self, sp_a, sp_b, se_a, se_b, sz_a, sz_b, spec, k, energy=35.0):
        line = np.arange(self.next_line, self.next_line + k)  # arrivals = new lines
        self.next_line += k
        add = dict(sp_a=sp_a, sp_b=sp_b, se_a=se_a, se_b=se_b, sz_a=sz_a, sz_b=sz_b,
                   pos=rng.random((k, 2)) * WORLD, energy=np.full(k, energy),
                   age=np.full(k, float(MATURITY)), sex=rng.integers(0, 2, k),
                   spec=np.full(k, spec, int), line=line)
        for key in PREY_KEYS:
            self.prey[key] = np.concatenate([self.prey[key], add[key]])

    def _append_pred(self, sp_a, sp_b, se_a, se_b, sz_a, sz_b, k):
        add = dict(sp_a=sp_a, sp_b=sp_b, se_a=se_a, se_b=se_b, sz_a=sz_a, sz_b=sz_b,
                   pos=rng.random((k, 2)) * WORLD, energy=np.full(k, 60.0),
                   age=np.full(k, float(P_MATURITY)), sex=rng.integers(0, 2, k))
        for key in PRED_KEYS:
            self.pred[key] = np.concatenate([self.pred[key], add[key]])

    def _rescue(self):
        """Rare immigration so a feature can't vanish forever (rescue effect)."""
        P = self.prey
        bs = TRAIT_BOUNDS
        species_list = (0, 1) if ENABLE_TWO_SPECIES else (0,)
        for sp in species_list:
            nsp = int((P["spec"] == sp).sum())
            if nsp == 0 or (nsp < 6 and rng.random() < 0.05):
                k = 8 if nsp == 0 else 4
                src = np.where(P["spec"] == sp)[0] if nsp else None
                sp_a, sp_b = self._imm_alleles(P, "sp", k, src, 1.0, 0.18, *bs["speed"])
                se_a, se_b = self._imm_alleles(P, "se", k, src, 12.0, 2.5, *bs["sense"])
                sz_a, sz_b = self._imm_alleles(P, "sz", k, src, 1.0, 0.22, *bs["size"])
                self._append_prey(sp_a, sp_b, se_a, se_b, sz_a, sz_b, sp, k)
                if nsp == 0:
                    self.last_event = "immigration"; self.event_until = self.t + 160
        if not ENABLE_PREDATORS:
            return
        Q = self.pred
        m = count(Q)
        if m == 0 or (m < 4 and rng.random() < 0.05):
            k = 5 if m == 0 else 2
            src = np.arange(m) if m else None
            sp_a, sp_b = self._imm_alleles(Q, "sp", k, src, 1.3, 0.2, *bs["speed"])
            se_a, se_b = self._imm_alleles(Q, "se", k, src, 15.0, 2.5, *bs["sense"])
            sz_a, sz_b = self._imm_alleles(Q, "sz", k, src, 1.4, 0.2, *bs["size"])
            self._append_pred(sp_a, sp_b, se_a, se_b, sz_a, sz_b, k)

    # -- used by keyboard toggles to add/remove whole groups live --
    def add_species(self, spec, k=25):
        a = founder_alleles(k, 1.0, 0.18, *TRAIT_BOUNDS["speed"])
        b = founder_alleles(k, 12.0, 2.5, *TRAIT_BOUNDS["sense"])
        c = founder_alleles(k, 1.0, 0.22, *TRAIT_BOUNDS["size"])
        self._append_prey(a[0], a[1], b[0], b[1], c[0], c[1], spec, k)

    def remove_species(self, spec):
        keep(self.prey, PREY_KEYS, self.prey["spec"] != spec)

    def add_predators(self, k=8):
        a = founder_alleles(k, 1.3, 0.2, *TRAIT_BOUNDS["speed"])
        b = founder_alleles(k, 15.0, 2.5, *TRAIT_BOUNDS["sense"])
        c = founder_alleles(k, 1.4, 0.2, *TRAIT_BOUNDS["size"])
        self._append_pred(a[0], a[1], b[0], b[1], c[0], c[1], k)

    def remove_predators(self):
        keep(self.pred, PRED_KEYS, np.zeros(count(self.pred), bool))

    # ------------------------------------------------------------------
    def _record(self):
        P = self.prey
        g = P["spec"] == 0
        b = P["spec"] == 1
        self.h_t.append(self.t)
        self.h_food.append(len(self.foods[0]) + len(self.foods[1]))
        self.h_temp.append(self.temperature())
        self.h_graz.append(int(g.sum()))
        self.h_brow.append(int(b.sum()))
        self.h_pred.append(count(self.pred))
        sp = speed_of(P)
        self.h_vg.append(sp[g].mean() if g.any() else np.nan)
        self.h_vb.append(sp[b].mean() if b.any() else np.nan)
        self.h_vp.append(speed_of(self.pred).mean() if count(self.pred) else np.nan)
        if count(P):
            lines = np.unique(P["line"])
            self.h_nlines.append(len(lines))
            self.h_orig.append(int((lines < self.n_founders).sum()))
        else:
            self.h_nlines.append(0)
            self.h_orig.append(0)


# ======================================================================
# Plain-English narrator
# ======================================================================
def _trend(arr, k=300):
    a = np.array(arr, dtype=float)
    a = a[~np.isnan(a)]
    if len(a) < 2 * k:
        return 0.0
    return a[-k:].mean() - a[-2 * k:-k].mean()


def narrate(s):
    # Event-driven messages take priority.
    if s.t < s.event_until and s.last_event == "extinction":
        return ("CATASTROPHE just struck! Most life died AT RANDOM - not the\n"
                "'best', just the unlucky. The few survivors now reseed the world\n"
                "and evolution takes a fresh path.  (bottleneck / founder effect)")
    if s.t < s.event_until and s.last_event == "immigration":
        return ("A species had died out locally - a few migrants wandered in from\n"
                "outside, adding their alleles and refounding it.\n"
                "(gene flow / the rescue effect)")
    vp, vg, vb = _trend(s.h_vp), _trend(s.h_vg), _trend(s.h_vb)
    if vp > 0.03 and (vg > 0.02 or vb > 0.02):
        return ("ARMS RACE: hunters are evolving to be faster, so the prey that\n"
                "happen to be faster escape and breed - making prey faster too.\n"
                "Nobody planned it; the slow ones just got eaten.  (directional\n"
                "selection + coevolution)")
    if s.h_graz and s.h_brow:
        g, b = s.h_graz[-1], s.h_brow[-1]
        warm = s.temperature() > 0
        lead = "Grazers" if g > b else "Browsers"
        favored = "Grazers (love warmth)" if warm else "Browsers (love cold)"
        return (f"Two species, each with its OWN food (grass vs shrubs), so neither\n"
                f"can starve the other out. Right now it's {'WARM' if warm else 'COLD'}, which favors\n"
                f"{favored}, so they lead for now - but the climate will flip\n"
                f"and so will the lead.  (resource partitioning -> coexistence)")
    return ("Inheritance + random mutation + non-random survival = evolution.\n"
            "Watch the numbers change. Nobody is steering this.")


# ======================================================================
# Visualisation
# ======================================================================
sim = Sim()

# ----------------------------------------------------------------- recording
_frames = []          # rolling buffer of recent rendered frames (downsampled)
_frame_i = 0
_paused = False

def _capture_frame():
    fig.canvas.draw()
    buf = np.asarray(fig.canvas.buffer_rgba())[..., :3]
    _frames.append(buf[::FRAME_STRIDE, ::FRAME_STRIDE].copy())
    if len(_frames) > MAX_FRAMES:
        del _frames[0]

def _save_recording(tag):
    if len(_frames) < 2:
        print("   (nothing recorded yet to save)"); return
    os.makedirs(RECORD_DIR, exist_ok=True)
    base = os.path.join(RECORD_DIR, f"evolution_{tag}")
    print(f"   saving {len(_frames)}-frame clip -> {base}.gif ...")
    try:
        from PIL import Image
        imgs = [Image.fromarray(f) for f in _frames]
        imgs[0].save(base + ".gif", save_all=True, append_images=imgs[1:],
                     duration=55, loop=0)
        print(f"   saved {base}.gif")
    except Exception as e:
        print("   gif save failed:", e)
    if SAVE_MP4:
        try:
            import imageio.v2 as imageio
            imageio.mimsave(base + ".mp4", _frames, fps=20)
            print(f"   saved {base}.mp4")
        except Exception:
            pass    # imageio/ffmpeg not installed -> the .gif is enough

# ----------------------------------------------------------------- figure
fig = plt.figure(figsize=(15.5, 10))
fig.canvas.manager.set_window_title("Evolution You Can Watch - Ecosystem Edition")
gs = fig.add_gridspec(4, 2, width_ratios=[1.3, 1.0],
                      height_ratios=[1, 1, 1, 1], hspace=0.9, wspace=0.22)

ax_world = fig.add_subplot(gs[0:3, 0])
ax_info  = fig.add_subplot(gs[3, 0]); ax_info.axis("off")
ax_pop   = fig.add_subplot(gs[0, 1])
ax_speed = fig.add_subplot(gs[1, 1])
ax_lin_t = fig.add_subplot(gs[2, 1])
ax_lin_b = fig.add_subplot(gs[3, 1])

ax_world.set_xlim(0, WORLD); ax_world.set_ylim(0, WORLD)
ax_world.set_aspect("equal"); ax_world.set_facecolor("#0d1b2a")
ax_world.set_xticks([]); ax_world.set_yticks([])
grass_scat = ax_world.scatter([], [], s=11, c=FOOD_COLOR[0], marker="s")
shrub_scat = ax_world.scatter([], [], s=14, c=FOOD_COLOR[1], marker="D")
graz_scat = ax_world.scatter([], [], s=34, c=SPEC_COLOR[0], marker="o",
                             edgecolors="white", linewidths=0.3)
brow_scat = ax_world.scatter([], [], s=34, c=SPEC_COLOR[1], marker="o",
                             edgecolors="white", linewidths=0.3)
pred_scat = ax_world.scatter([], [], s=120, c="#d11149", marker="^",
                             edgecolors="black", linewidths=0.7)
world_title = ax_world.set_title("")
# Plain-word legend.
ax_world.scatter([], [], c=FOOD_COLOR[0], marker="s", label="grass (Grazer food)")
ax_world.scatter([], [], c=FOOD_COLOR[1], marker="D", label="shrubs (Browser food)")
ax_world.scatter([], [], c=SPEC_COLOR[0], marker="o", edgecolors="white",
                 label="Grazers (warm-loving prey)")
ax_world.scatter([], [], c=SPEC_COLOR[1], marker="o", edgecolors="white",
                 label="Browsers (cold-hardy prey)")
ax_world.scatter([], [], c="#d11149", marker="^", edgecolors="black",
                 label="Hunters (predators)")
ax_world.legend(loc="upper right", fontsize=7.5, facecolor="#1b263b",
                labelcolor="white", framealpha=0.7)

ax_pop.set_title("How many of each are alive (the food web in action)", fontsize=9.5)
ax_pop.set_xlabel("time")
(l_graz,) = ax_pop.plot([], [], color=SPEC_COLOR[0], label="Grazers")
(l_brow,) = ax_pop.plot([], [], color=SPEC_COLOR[1], label="Browsers")
(l_pred,) = ax_pop.plot([], [], color="#d11149", label="Hunters")
(l_food,) = ax_pop.plot([], [], color="#7CFC00", lw=0.8, alpha=0.6, label="plants/3")
ax_pop.legend(fontsize=7.5, loc="upper left", ncol=2); ax_pop.grid(alpha=0.2)

ax_speed.set_title("Average SPEED evolving (the arms race)", fontsize=9.5)
ax_speed.set_xlabel("time")
(s_graz,) = ax_speed.plot([], [], color=SPEC_COLOR[0], label="Grazer speed")
(s_brow,) = ax_speed.plot([], [], color=SPEC_COLOR[1], label="Browser speed")
(s_pred,) = ax_speed.plot([], [], color="#d11149", label="Hunter speed")
ax_speed.legend(fontsize=7.5, loc="upper left"); ax_speed.grid(alpha=0.2)

ax_lin_t.set_title("Family lines still alive  (common descent)", fontsize=9.5)
ax_lin_t.set_xlabel("time")
(l_nlines,) = ax_lin_t.plot([], [], color="#6a4c93", label="family lines alive")
(l_orig,)   = ax_lin_t.plot([], [], color="#b5179e", lw=0.9,
                            label="original founders left")
ax_lin_t.legend(fontsize=6.5, loc="upper right"); ax_lin_t.grid(alpha=0.2)

ax_lin_b.set_title("Biggest living family lines now", fontsize=9.5)

info_text = ax_info.text(0.0, 0.98, "", va="top", ha="left", fontsize=8.5,
                         family="monospace", transform=ax_info.transAxes)
fig.text(0.5, 0.012,
         "Mutations are RANDOM.  Survival is NOT.  That filter - repeated over "
         "generations - is natural selection.  No designer required.",
         ha="center", fontsize=10, style="italic", color="#1d3557")


def _ext_lines(ax):
    for ln in list(ax.lines):
        if getattr(ln, "_is_ext", False):
            ln.remove()
    for xt in sim.ext_times:
        ln = ax.axvline(xt, color="#9d0208", ls=":", lw=1.0, alpha=0.6)
        ln._is_ext = True


def draw():
    P, Q = sim.prey, sim.pred
    grass_scat.set_offsets(sim.foods[0] if len(sim.foods[0]) else np.empty((0, 2)))
    shrub_scat.set_offsets(sim.foods[1] if len(sim.foods[1]) else np.empty((0, 2)))
    g = P["spec"] == 0; b = P["spec"] == 1
    graz_scat.set_offsets(P["pos"][g] if g.any() else np.empty((0, 2)))
    brow_scat.set_offsets(P["pos"][b] if b.any() else np.empty((0, 2)))
    pred_scat.set_offsets(Q["pos"] if count(Q) else np.empty((0, 2)))

    temp = sim.temperature()
    clim = ("OFF" if not ENABLE_CLIMATE else
            "WARM" if temp > 0.1 else "COLD" if temp < -0.1 else "mild")
    pause = "   [PAUSED]" if _paused else ""
    world_title.set_text(
        f"t={sim.t}   climate: {clim} ({temp:+.2f})   |   "
        f"Grazers {int(g.sum())}  Browsers {int(b.sum())}  Hunters {count(Q)}  "
        f"plants {len(sim.foods[0]) + len(sim.foods[1])}{pause}")

    l_graz.set_data(sim.h_t, sim.h_graz)
    l_brow.set_data(sim.h_t, sim.h_brow)
    l_pred.set_data(sim.h_t, sim.h_pred)
    l_food.set_data(sim.h_t, np.array(sim.h_food) / 3.0)
    _ext_lines(ax_pop)
    ax_pop.relim(); ax_pop.autoscale_view()

    s_graz.set_data(sim.h_t, sim.h_vg)
    s_brow.set_data(sim.h_t, sim.h_vb)
    s_pred.set_data(sim.h_t, sim.h_vp)
    _ext_lines(ax_speed)
    ax_speed.relim(); ax_speed.autoscale_view()

    # --- family tree: lines alive over time ---
    l_nlines.set_data(sim.h_t, sim.h_nlines)
    l_orig.set_data(sim.h_t, sim.h_orig)
    _ext_lines(ax_lin_t)
    ax_lin_t.relim(); ax_lin_t.autoscale_view()

    # --- family tree: biggest living lines right now (redrawn each frame) ---
    ax_lin_b.clear()
    ax_lin_b.set_title("Biggest living family lines now", fontsize=9.5)
    if count(P):
        lines, counts = np.unique(P["line"], return_counts=True)
        order = np.argsort(counts)[::-1][:10]
        tl, tc = lines[order], counts[order]
        ypos = np.arange(len(tl))[::-1]
        ax_lin_b.barh(ypos, tc, color=[plt.cm.tab20(int(l) % 20) for l in tl])
        ax_lin_b.set_yticks(ypos)
        ax_lin_b.set_yticklabels([f"#{int(l)}" for l in tl], fontsize=6)
        ax_lin_b.set_xlabel("members", fontsize=8)
    ax_lin_b.tick_params(labelsize=6)

    msg = narrate(sim)
    nlines = sim.h_nlines[-1] if sim.h_nlines else 0
    norig = sim.h_orig[-1] if sim.h_orig else 0
    tog = (f"Pred {'ON' if ENABLE_PREDATORS else 'off'} | "
           f"Climate {'ON' if ENABLE_CLIMATE else 'off'} | "
           f"eXtinct {'ON' if ENABLE_EXTINCTIONS else 'off'} | "
           f"2species {'ON' if ENABLE_TWO_SPECIES else 'off'} | "
           f"Mutation {'ON' if ENABLE_MUTATION else 'off'}")
    nums = (f"WHAT'S HAPPENING (plain English)\n"
            f"--------------------------------\n{msg}\n\n"
            f"FAMILY TREE: {nlines} family lines alive; {norig} of the "
            f"{sim.n_founders} original\nfounders still have living descendants "
            f"(common descent).\n\n"
            f"LIVE NUMBERS  t={sim.t}   eaten {sim.killed_by_pred}   "
            f"extinctions {len(sim.ext_times)}\n"
            f"keys: [p][c][x][t][m]=toggle features  [s]=save clip  [space]=pause\n"
            f"{tog}\n"
            f"science check -> docs/SCIENTIFIC_BASIS.md  (every mechanism mapped to Biology 2e)")
    info_text.set_text(nums)


def update(_frame):
    global _frame_i
    if not _paused:
        for _ in range(STEPS_PER_FRAME):
            sim.step()
    draw()
    _frame_i += 1
    if _frame_i % CAPTURE_EVERY == 0:
        _capture_frame()
    if sim.save_request:                 # set by a mass extinction
        _save_recording(sim.save_request)
        sim.save_request = None
    return ()


def on_key(event):
    """Live feature toggles + save + pause (see header for the key list)."""
    global ENABLE_PREDATORS, ENABLE_CLIMATE, ENABLE_EXTINCTIONS
    global ENABLE_TWO_SPECIES, ENABLE_MUTATION, _paused
    k = (event.key or "").lower()
    if k == "p":
        ENABLE_PREDATORS = not ENABLE_PREDATORS
        sim.add_predators(8) if ENABLE_PREDATORS else sim.remove_predators()
    elif k == "c":
        ENABLE_CLIMATE = not ENABLE_CLIMATE
    elif k == "x":
        ENABLE_EXTINCTIONS = not ENABLE_EXTINCTIONS
    elif k == "t":
        ENABLE_TWO_SPECIES = not ENABLE_TWO_SPECIES
        sim.add_species(1, 25) if ENABLE_TWO_SPECIES else sim.remove_species(1)
    elif k == "m":
        ENABLE_MUTATION = not ENABLE_MUTATION
    elif k == "s":
        _save_recording(f"manual_t{sim.t}")
    elif k == " ":
        _paused = not _paused


fig.canvas.mpl_connect("key_press_event", on_key)
ani = FuncAnimation(fig, update, interval=25, blit=False, cache_frame_data=False)

if __name__ == "__main__":
    print(__doc__)
    print("Starting... close the window to stop.\n")
    plt.show()
