"""
Natural Selection Simulator
===========================

A live, animated model of evolution by natural selection.

The world is a square arena. Each generation, food is scattered around.
Creatures spawn on the edges and forage. Each creature has three HERITABLE
traits that mutate slightly when passed to offspring:

    speed  - how far it moves per step   (faster = reach food first)
    sense  - how far it can "see" food    (smell food from farther away)
    size   - body size                    (needed to survive, but costly)

There is a TRADE-OFF (this is what makes selection interesting):
metabolic energy cost per step rises with size, speed and sense:

    cost ~ size^3 * speed^2 + sense

So "be huge, fast and all-seeing" is not a free win - it burns energy.

End-of-generation rules (the selection pressure):
    ate 0 food  -> dies, no offspring
    ate 1 food  -> survives to next generation
    ate >=2 food -> survives AND produces one mutated offspring

Watch the trait distributions on the right shift over generations: that
shift IS evolution. The left panel is the live world; the right panels
are the numbers.

Run:  python evolution.py

References (full bibliography in REFERENCES.bib / docs/REFERENCES.md):
  * Darwin, C. (1859). On the Origin of Species. John Murray.
  * Fisher, R.A. (1930). The Genetical Theory of Natural Selection. Clarendon.
Maps to OpenStax Biology 2e Section 18.1 (natural selection).
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

# ----------------------------------------------------------------------
# Tunable parameters
# ----------------------------------------------------------------------
WORLD = 100.0          # arena is WORLD x WORLD
N_FOOD = 70            # food pellets scattered each generation
START_POP = 30         # creatures in generation 0
STEPS_PER_GEN = 120    # foraging timesteps per generation
MUT = 0.10             # mutation strength (fractional std-dev)
SEED = 7               # RNG seed for reproducibility

rng = np.random.default_rng(SEED)


# ----------------------------------------------------------------------
# Simulation state
# ----------------------------------------------------------------------
class Sim:
    def __init__(self):
        # Trait arrays, one entry per living creature.
        self.speed = np.full(START_POP, 1.0)
        self.sense = np.full(START_POP, 12.0)
        self.size = np.full(START_POP, 1.0)
        self._new_generation(first=True)

        # History for the line plots.
        self.gen = 0
        self.hist_gen = []
        self.hist_pop = []
        self.hist_speed = []
        self.hist_sense = []
        self.hist_size = []

    def _spawn_positions(self, n):
        """Place n creatures randomly on the four edges of the arena."""
        pos = np.zeros((n, 2))
        edge = rng.integers(0, 4, n)
        t = rng.random(n) * WORLD
        pos[edge == 0] = np.c_[t[edge == 0], np.zeros((edge == 0).sum())]
        pos[edge == 1] = np.c_[t[edge == 1], np.full((edge == 1).sum(), WORLD)]
        pos[edge == 2] = np.c_[np.zeros((edge == 2).sum()), t[edge == 2]]
        pos[edge == 3] = np.c_[np.full((edge == 3).sum(), WORLD), t[edge == 3]]
        return pos

    def _new_generation(self, first=False):
        """Reset positions, scatter food, zero out food eaten + energy."""
        n = len(self.speed)
        self.pos = self._spawn_positions(n)
        self.eaten = np.zeros(n, dtype=int)
        # Energy budget: bigger/faster/sensing creatures get a smaller budget
        # because metabolism is expensive. This encodes the trade-off.
        self.energy = 100.0 / (1.0 + self.size**3 * self.speed**2 + 0.05 * self.sense)
        self.energy *= 100.0  # scale so creatures can actually move a while
        self.food = rng.random((N_FOOD, 2)) * WORLD
        self.step = 0

    def step_world(self):
        """Advance the foraging simulation by one timestep."""
        n = len(self.pos)
        if n == 0 or len(self.food) == 0:
            self.step += 1
            return

        alive = self.energy > 0
        for i in np.where(alive)[0]:
            # Find nearest food within this creature's sense range.
            if len(self.food) == 0:
                break
            d = np.linalg.norm(self.food - self.pos[i], axis=1)
            j = np.argmin(d)
            if d[j] <= self.sense[i]:
                direction = self.food[j] - self.pos[i]
                direction /= (np.linalg.norm(direction) + 1e-9)
            else:
                # No food sensed -> random wander.
                ang = rng.random() * 2 * np.pi
                direction = np.array([np.cos(ang), np.sin(ang)])

            move = direction * self.speed[i]
            self.pos[i] = np.clip(self.pos[i] + move, 0, WORLD)

            # Energy spent this step scales with the costly traits.
            self.energy[i] -= 0.5 + self.size[i] ** 3 * self.speed[i] ** 2 * 0.4

            # Eat any food we're now sitting on.
            d = np.linalg.norm(self.food - self.pos[i], axis=1)
            hit = d <= (1.5 + self.size[i])
            if hit.any():
                self.eaten[i] += int(hit.sum())
                self.food = self.food[~hit]

        self.step += 1

    def select_and_reproduce(self):
        """Apply selection at the end of a generation and build the next one."""
        survive = self.eaten >= 1
        reproduce = self.eaten >= 2

        s_speed = self.speed[survive]
        s_sense = self.sense[survive]
        s_size = self.size[survive]

        # Offspring inherit parent traits with multiplicative gaussian mutation.
        p_speed = self.speed[reproduce]
        p_sense = self.sense[reproduce]
        p_size = self.size[reproduce]
        k = len(p_speed)

        def mutate(vals, lo, hi):
            child = vals * rng.normal(1.0, MUT, len(vals))
            return np.clip(child, lo, hi)

        c_speed = mutate(p_speed, 0.2, 6.0)
        c_sense = mutate(p_sense, 1.0, 40.0)
        c_size = mutate(p_size, 0.3, 4.0)

        # Record stats for the generation that just ended (survivors).
        self.gen += 1
        self.hist_gen.append(self.gen)
        self.hist_pop.append(len(s_speed) + k)
        if len(s_speed) + k > 0:
            alls = np.concatenate([s_speed, c_speed])
            alln = np.concatenate([s_sense, c_sense])
            allz = np.concatenate([s_size, c_size])
            self.hist_speed.append(alls.mean())
            self.hist_sense.append(alln.mean())
            self.hist_size.append(allz.mean())
        else:
            self.hist_speed.append(0)
            self.hist_sense.append(0)
            self.hist_size.append(0)

        # Assemble next generation = survivors + new offspring.
        self.speed = np.concatenate([s_speed, c_speed])
        self.sense = np.concatenate([s_sense, c_sense])
        self.size = np.concatenate([s_size, c_size])

        self._new_generation()


# ----------------------------------------------------------------------
# Visualisation
# ----------------------------------------------------------------------
sim = Sim()

fig = plt.figure(figsize=(14, 7.5))
fig.canvas.manager.set_window_title("Natural Selection Simulator")
gs = fig.add_gridspec(3, 2, width_ratios=[1.3, 1.0], hspace=0.55, wspace=0.22)

ax_world = fig.add_subplot(gs[:, 0])
ax_lines = fig.add_subplot(gs[0, 1])
ax_traits = fig.add_subplot(gs[1, 1])
ax_hist = fig.add_subplot(gs[2, 1])

# --- world panel ---
ax_world.set_xlim(0, WORLD)
ax_world.set_ylim(0, WORLD)
ax_world.set_aspect("equal")
ax_world.set_facecolor("#0d1b2a")
ax_world.set_xticks([])
ax_world.set_yticks([])
food_scat = ax_world.scatter([], [], s=18, c="#90ee90", marker="s", label="food")
crit_scat = ax_world.scatter([], [], s=60, c=[], cmap="autumn",
                             vmin=0.3, vmax=4.0, edgecolors="white", linewidths=0.4)
world_title = ax_world.set_title("")

cbar = fig.colorbar(crit_scat, ax=ax_world, fraction=0.046, pad=0.02)
cbar.set_label("body size (trait, color)")

# --- mean-trait-over-time lines ---
ax_lines.set_title("Mean traits over generations")
ax_lines.set_xlabel("generation")
(line_speed,) = ax_lines.plot([], [], color="#e63946", label="speed")
(line_sense,) = ax_lines.plot([], [], color="#457b9d", label="sense /10")
(line_size,) = ax_lines.plot([], [], color="#f4a261", label="size")
ax_lines.legend(fontsize=8, loc="upper left")
ax_lines.grid(alpha=0.2)

# --- population over time ---
ax_traits.set_title("Population size over generations")
ax_traits.set_xlabel("generation")
(line_pop,) = ax_traits.plot([], [], color="#2a9d8f")
ax_traits.grid(alpha=0.2)

# --- live trait histogram ---
ax_hist.set_title("Current speed distribution")
ax_hist.set_xlabel("speed")
ax_hist.set_ylabel("count")

stats_text = fig.text(0.015, 0.015, "", fontsize=9, family="monospace",
                      va="bottom", color="#333333")


def draw():
    # World.
    if len(sim.food):
        food_scat.set_offsets(sim.food)
    else:
        food_scat.set_offsets(np.empty((0, 2)))
    if len(sim.pos):
        crit_scat.set_offsets(sim.pos)
        crit_scat.set_array(sim.size)
        crit_scat.set_sizes(30 + sim.size * 40)
    else:
        crit_scat.set_offsets(np.empty((0, 2)))

    world_title.set_text(
        f"Generation {sim.gen}   |   step {sim.step}/{STEPS_PER_GEN}   "
        f"|   creatures alive: {(sim.energy > 0).sum()}   |   food left: {len(sim.food)}"
    )

    # Lines.
    if sim.hist_gen:
        line_speed.set_data(sim.hist_gen, sim.hist_speed)
        line_sense.set_data(sim.hist_gen, np.array(sim.hist_sense) / 10.0)
        line_size.set_data(sim.hist_gen, sim.hist_size)
        ax_lines.relim(); ax_lines.autoscale_view()

        line_pop.set_data(sim.hist_gen, sim.hist_pop)
        ax_traits.relim(); ax_traits.autoscale_view()

    # Histogram (redraw bars each frame).
    ax_hist.clear()
    ax_hist.set_title("Current speed distribution")
    ax_hist.set_xlabel("speed"); ax_hist.set_ylabel("count")
    if len(sim.speed):
        ax_hist.hist(sim.speed, bins=12, color="#e63946", alpha=0.8,
                     edgecolor="white")

    # Numeric readout.
    if len(sim.speed):
        txt = (f"LIVE NUMBERS    gen {sim.gen:>3}   pop {len(sim.speed):>3}\n"
               f"  speed  mean {sim.speed.mean():5.2f}  min {sim.speed.min():5.2f}  max {sim.speed.max():5.2f}\n"
               f"  sense  mean {sim.sense.mean():5.2f}  min {sim.sense.min():5.2f}  max {sim.sense.max():5.2f}\n"
               f"  size   mean {sim.size.mean():5.2f}  min {sim.size.min():5.2f}  max {sim.size.max():5.2f}")
        stats_text.set_text(txt)


def update(_frame):
    if sim.step >= STEPS_PER_GEN or len(sim.food) == 0 or (sim.energy <= 0).all():
        sim.select_and_reproduce()
        # Print the numbers to the console too.
        if sim.hist_gen:
            print(f"Gen {sim.gen:>3} | pop {sim.hist_pop[-1]:>3} | "
                  f"mean speed {sim.hist_speed[-1]:5.2f} | "
                  f"mean sense {sim.hist_sense[-1]:5.2f} | "
                  f"mean size {sim.hist_size[-1]:5.2f}")
        if len(sim.speed) == 0:
            print("\nPopulation went extinct.")
            ani.event_source.stop()
    else:
        sim.step_world()
    draw()
    return ()


ani = FuncAnimation(fig, update, interval=30, blit=False, cache_frame_data=False)

if __name__ == "__main__":
    print("Natural Selection Simulator - close the window to stop.\n")
    plt.show()
