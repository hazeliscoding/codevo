# 04 · Modes of Selection & Fitness

[← Drift, Bottlenecks & Gene Flow](03-drift-bottlenecks-and-gene-flow.md) · [Index](README.md) · [Next: Population Growth & Regulation →](05-population-growth-and-regulation.md)

---

## 🎯 Learning objectives

- Define **Darwinian fitness** and **relative fitness**.
- Distinguish **stabilizing**, **directional**, and **diversifying** selection.
- Explain **frequency-dependent** selection and how favoring the rare preserves diversity.
- Recognize each mode at work in the simulation.

## 📖 Textbook map

- _Biology 2e_ **§19.3** — Adaptive Evolution (fitness; modes of selection).

---

## 🧠 Concepts

### Fitness is relative

An organism's **Darwinian (evolutionary) fitness** is its ability to survive and reproduce —
its contribution to the next generation's gene pool. What matters is not the absolute number
but the comparison:

> "It [is] not the absolute fitness that counts, but rather how it compares to the other
> organisms in the population. Scientists call this concept **relative fitness**." (§19.3)

### The modes of selection (§19.3)

| Mode | What's favored | Effect on variation |
|---|---|---|
| **Stabilizing** | the **average** phenotype | **less** variation |
| **Directional** | one **extreme** end of the range | shifts the mean |
| **Diversifying** | **two+ extremes**, against the middle | **more** variation |
| **Frequency-dependent** | the **common** (positive) or the **rare** (negative) | − increases diversity, + decreases it |

- **Directional** is the classic "the environment changed, so the trait shifted" — like the
  Grant finches' beaks, or our prey getting faster under predation.
- **Stabilizing** trims the extremes (e.g. very large and very small are both worse).
- **Negative frequency-dependent** selection "serves to **increase** the population's genetic
  variability by selecting for rare phenotypes" — a key way variation is *maintained* (and a
  cousin of how two competitors coexist, §06).

### Selection is not the whole story

> "Not all evolution is adaptive … other forces of evolution, including genetic drift and
> gene flow, often … introduc[e] deleterious alleles. **Evolution has no purpose.**" (§19.3)

---

## 💻 In the code

- **Fitness** is **emergent**, not assigned. A creature's energy (from eating, minus
  metabolism) gates whether it survives and breeds (`_reproduce_prey` requires
  `energy ≥ REPRO_FRAC · capacity`). Faster/sharper foragers and better escapers simply end up
  with more offspring — *relative* fitness, realized.
- **Directional selection** — predators catch the slow (catch chance rises with the
  predator-minus-prey speed gap in `_pred_turn`), so prey **speed** is pushed one way; the
  arms race makes predators faster too.
- **Environment-dependent / fluctuating selection** — `SPEC_COLD` / `SPEC_HEAT` and the
  seasonal `temperature()` make the favored type flip with the climate. In
  `evolution_realistic.py` this shows up as **body size oscillating** with the seasons.
- **Frequency-dependent flavor** — see §06: each species rebounds when **rare** (its own food
  is uncontested), which is the negative-frequency-dependent logic that keeps both around.

## 🔬 Try it

1. **Directional, live.** In `evolution_ecosystem.py`, watch the **"Average SPEED"** panel
   climb. Press **`p`** to remove predators and watch the upward push on prey speed ease off.
2. **Fluctuating optimum.** Run `evolution_realistic.py` and watch **mean body size** track
   the temperature wave — no single value wins; the optimum moves (§18.1 + §19.3).
3. **Rare-is-good.** In the ecosystem, after one prey species is knocked low, watch it recover
   strongly — being rare (and having its niche to itself) is an advantage.

## ✅ Check yourself

<details>
<summary>1. Prey speed climbs from 1.0 to 3.0 under predation. Which mode is this?</summary>

**Directional selection** — one end of the speed range (faster) is consistently favored, so
the mean shifts that way. (§19.3)
</details>

<details>
<summary>2. Body size goes up in cold, down in warmth, never settling. What's going on?</summary>

The **environment is changing**, so the favored phenotype changes with it (a form of balancing
/ fluctuating selection). "The same traits are not always selected because environmental
conditions can change." (§18.1, §19.3)
</details>

<details>
<summary>3. Why does favoring the rare phenotype <em>preserve</em> diversity?</summary>

Because as soon as a type becomes common it loses its advantage, so no single type can take
over — **negative frequency-dependent selection** "increase[s] the population's genetic
variability." (§19.3)
</details>

---

[← Drift, Bottlenecks & Gene Flow](03-drift-bottlenecks-and-gene-flow.md) · [Index](README.md) · [Next: Population Growth & Regulation →](05-population-growth-and-regulation.md)
