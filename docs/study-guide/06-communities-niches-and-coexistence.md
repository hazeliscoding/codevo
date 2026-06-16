# 06 · Communities, Niches & Coexistence

[← Population Growth & Regulation](05-population-growth-and-regulation.md) · [Index](README.md) · [Next: The Canonical Models →](07-canonical-models-proving-it-with-math.md)

---

## 🎯 Learning objectives

- Define **community**, **niche**, and **species diversity**.
- State the **competitive exclusion principle** and predict its outcome.
- Explain **resource partitioning** as the escape hatch that lets competitors coexist.
- Connect predator-prey **coevolution** (the arms race) to directional selection.

## 📖 Textbook map

- _Biology 2e_ **§45.6** — Community Ecology (competitive exclusion, resource partitioning,
  niches, predator-prey).

---

## 🧠 Concepts

### Niches and the exclusion principle

A **niche** describes "how [a species] acquire[s] the resources they need and how they interact
with other species" (§45.6). The key rule:

> "The **competitive exclusion principle** states that two species cannot occupy the same
> niche in a habitat. … different species cannot coexist … if they are competing for **all the
> same resources**." (§45.6)

If two species need exactly the same thing, the slightly better competitor wins and the other
is driven out. Coexistence requires *difference*.

### Resource partitioning — the escape hatch

> "[If species] use [the habitat] at different times, or feed[s] during a different time of
> day, called **resource partitioning** … [they] occupy different microniches. These organisms
> **coexist by minimizing direct competition**." (§45.6)

Different food, different space, or different timing → different niches → coexistence.

### Coevolution: the arms race

Predator and prey impose selection **on each other**. Faster prey escape, so prey speed rises;
that favors faster predators, which favors still-faster prey… Neither "wins" — they chase each
other. This reciprocal **directional selection** (§04) between species is **coevolution**.

---

## 💻 In the code

This chapter is the one CodeEvo learned **the hard way** — and it matches the textbook exactly.

- **Competitive exclusion, observed.** Early versions had both prey species eat the **same**
  plants. One species *always* drove the other extinct — precisely §45.6's prediction.
- **Resource partitioning, the fix.** Each species now has its **own** food: Grazers eat
  **grass** (`foods[0]`), Browsers eat **shrubs** (`foods[1]`). Different niches → robust
  coexistence. (See `SCIENTIFIC_BASIS.md` §2 for the full story.)
- **Different climate niches too.** `SPEC_COLD` / `SPEC_HEAT` make Grazers warm-loving and
  Browsers cold-loving, so the seasons hand the lead back and forth (each is favored when
  *rare-for-the-season* — a frequency-dependent flavor, §04).
- **Coevolution.** The speed arms race lives in `_pred_turn()` (catch chance depends on the
  predator-vs-prey speed gap); both predator and prey speeds climb on the **"Average SPEED"**
  panel.

## 🔬 Try it

1. **See coexistence.** In `evolution_ecosystem.py`, both **Grazers** and **Browsers** persist
   indefinitely, trading the lead as the climate flips — neither excludes the other.
2. **Break it (thought experiment / code).** Per §45.6, if you made them share one food they'd
   collapse to one species. That's the exclusion principle — and why partitioning matters.
3. **Climate drives the turnover.** Press **`c`** to freeze climate: the see-saw flattens
   because the seasonal advantage that keeps flipping the lead is gone.
4. **Watch the arms race.** Compare prey and predator speed trends; press **`p`** to remove
   predators and watch the prey's upward speed pressure relax.

## ✅ Check yourself

<details>
<summary>1. Two finch species eat the exact same seeds in the same place. Predict the outcome.</summary>

One outcompetes and **excludes** the other (**competitive exclusion principle**) — they can't
share an identical niche. (§45.6)
</details>

<details>
<summary>2. How do CodeEvo's two prey species avoid that fate?</summary>

**Resource partitioning** — each eats a different food (grass vs. shrubs) and prefers a
different climate, so they occupy **different niches** and stop competing head-on. (§45.6)
</details>

<details>
<summary>3. Prey evolve to be faster, then predators do too, then prey again. What's this called?</summary>

**Coevolution** — reciprocal directional selection between interacting species (a predator-prey
arms race). (§45.6, §19.3)
</details>

---

[← Population Growth & Regulation](05-population-growth-and-regulation.md) · [Index](README.md) · [Next: The Canonical Models →](07-canonical-models-proving-it-with-math.md)

_That's the guide. Now go open the app and try to catch it being unscientific — the toggles
are right there._
