# 05 · Population Growth & Regulation

[← Modes of Selection & Fitness](04-modes-of-selection-and-fitness.md) · [Index](README.md) · [Next: Communities, Niches & Coexistence →](06-communities-niches-and-coexistence.md)

---

## 🎯 Learning objectives

- Contrast **exponential** and **logistic** growth, and define **carrying capacity (K)**.
- Read the logistic term **(K − N)/K** and explain why growth slows as N → K.
- Distinguish **density-dependent** from **density-independent** regulation.
- Explain the **predator-prey cycle** and why the predator lags the prey.

## 📖 Textbook map

- _Biology 2e_ **§45.1–45.3** — Demography, life histories, environmental limits (logistic
  growth, carrying capacity).
- _Biology 2e_ **§45.4** — Population dynamics & regulation (density-dependence,
  predator-prey).

---

## 🧠 Concepts

### Exponential vs. logistic

With unlimited resources, a population grows **exponentially** (a J-curve). Real resources are
limited, so growth is **logistic** — it slows and levels off at the **carrying capacity, K**:
"the maximum population size that a particular environment can support" (§45.3).

The logistic growth rate multiplies the exponential rate by a braking factor:

$$\frac{dN}{dt} = r_{\max}\,N\,\underbrace{\frac{K - N}{K}}_{\text{fraction of K still free}}$$

- When **N is small**, $(K-N)/K \approx 1$ → near-exponential growth.
- When **N → K**, $(K-N)/K \to 0$ → growth stops.
- When **N > K**, the factor goes **negative** → the population declines.

Real populations "oscillate around [their] carrying capacity" (§45.3) rather than sitting
perfectly on it — exactly the wobble you see in the population chart.

### Two kinds of regulation (§45.4)

- **Density-dependent** factors get stronger as the population gets denser: **predation**,
  **competition**, disease. (More mouths → less food each → more death/less breeding.)
- **Density-independent** factors hit regardless of density: **weather/climate**. "The same
  holds true for cold winter weather" whether density is high or low (§45.4).

### The predator-prey cycle (§45.6)

The classic lynx & snowshoe-hare data: predator and prey populations **cycle**, with the
**predator lagging the prey by 1–2 years**. More prey → predators well-fed → predators
increase → they over-eat the prey → prey crash → predators starve → prey recover → repeat.

---

## 💻 In the code

- **Logistic brake = (K − N)/K.** Breeding probability in `_reproduce_prey()` is
  `p_eff = P_MATE · max(0, 1 − nsp / CARRYING_PREY)` — that `1 − N/K` factor **is** the
  textbook's logistic term. Near capacity, breeding stops; far below it, it's fast.
- **Density-dependent forces.** Predation (`_pred_turn`) and competition for finite food
  intensify as crowding rises.
- **Density-independent force.** The seasonal cold/heat mortality (`p_season` in `_prey_turn`,
  scaled by `SEASON_K`) is applied per-individual **regardless of population size** — a
  textbook density-independent factor (weather).
- **Predator-prey dynamics.** Predators eat prey (`E_PREY`, `CATCH_R`) and starve without
  them; their numbers chase the prey's, with a lag — visible on the **population panel**.

## 🔬 Try it

1. **Watch it ride K.** The prey lines rise, overshoot, dip, and **oscillate around** a level
   — the logistic curve's real-world wobble (§45.3, the seal example).
2. **Density-independent shock.** Press **`c`** to turn climate **off**: the seasonal die-offs
   vanish and the wobble changes character — you've removed a density-independent regulator.
3. **Predator lag.** Watch the **Hunters** line trail the prey lines: prey rise first, hunters
   follow, prey dip, hunters dip after.
4. **Remove the predator.** Press **`p`**: prey are now regulated by food/competition alone —
   compare the new equilibrium.

## ✅ Check yourself

<details>
<summary>1. The population sits near 250 and breeding has nearly stopped. What is (K−N)/K?</summary>

Close to **0** — N is near the carrying capacity K, so almost none of K is "free" and growth
brakes to a halt. (§45.3)
</details>

<details>
<summary>2. A cold snap kills 30% of a sparse population and 30% of a dense one. Density-dependent or independent?</summary>

**Density-independent** — the *proportion* killed doesn't depend on how crowded the population
is. Weather is the classic example. (§45.4)
</details>

<details>
<summary>3. Why does the predator population peak <em>after</em> the prey?</summary>

Predators can only grow once prey are abundant (food), and they only crash once they've
over-eaten the prey — so their curve **lags** the prey's by a cycle. (§45.6)
</details>

---

[← Modes of Selection & Fitness](04-modes-of-selection-and-fitness.md) · [Index](README.md) · [Next: Communities, Niches & Coexistence →](06-communities-niches-and-coexistence.md)
