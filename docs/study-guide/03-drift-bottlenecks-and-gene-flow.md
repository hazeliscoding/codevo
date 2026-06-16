# 03 · Drift, Bottlenecks & Gene Flow

[← Genes, Variation & Mutation](02-genes-variation-and-mutation.md) · [Index](README.md) · [Next: Modes of Selection & Fitness →](04-modes-of-selection-and-fitness.md)

---

## 🎯 Learning objectives

- State the **Hardy-Weinberg** idea: with no evolutionary forces, allele frequencies don't change.
- Define **genetic drift** and explain why **small** populations feel it more.
- Distinguish the **bottleneck effect** from the **founder effect**.
- Define **gene flow** and **nonrandom mating**, and recognize them in the simulation.
- Read a **family-tree / lineage** plot as evidence of **common descent**.

## 📖 Textbook map

- _Biology 2e_ **§19.1** — Population Evolution (gene pool, Hardy-Weinberg).
- _Biology 2e_ **§19.2** — Population Genetics (drift, bottleneck, founder effect, gene flow,
  nonrandom mating).

---

## 🧠 Concepts

### The null model: Hardy-Weinberg

If a population is **not** evolving, its allele frequencies stay put generation after
generation. For two alleles at frequencies $p$ and $q$:

$$p + q = 1 \qquad\Rightarrow\qquad p^2 + 2pq + q^2 = 1$$

(the genotype frequencies). Real populations never quite sit at this **equilibrium** — and the
*reasons* they drift away from it are the forces below. Hardy-Weinberg is the "nothing is
happening" baseline you measure change against.

### Genetic drift — evolution by chance

> "Sometimes, allele frequencies within a population change randomly … We call this phenomenon
> **genetic drift** … the effect of chance on a population's gene pool." (§19.2)

By luck, some individuals leave more offspring than others **regardless of fitness**. The
textbook's key rule:

> "**Small populations are more susceptible** to the forces of genetic drift. Large
> populations … are buffered against the effects of chance." (§19.2)

### Catastrophes: the bottleneck effect

> "Natural events, such as an earthquake … that kills — **at random** — a large portion of the
> population, can magnify genetic drift. Known as the **bottleneck effect**, it results in
> suddenly wiping out a large portion of the gene pool … the survivors' genetic structure
> becomes the entire population's." (§19.2)

A **founder effect** is the cousin of this: a small, unrepresentative group starts a *new*
population somewhere. Both shrink diversity by chance.

### Migration: gene flow & nonrandom mating

- **Gene flow** — "the flow of alleles in and out of a population due to the migration of
  individuals or gametes" (§19.2).
- **Nonrandom mating** — mating that isn't uniform, e.g. by mate choice or simply by
  **physical location**: "not all individuals will have equal access to one another" (§19.2).

### Common descent, made visible

Because every offspring belongs to its mother's **family line**, you can watch lines die out
until everyone alive descends from a few ancestors — the literal meaning of "descent with
modification" (§18.1) and "change in a gene pool over generations" (§19.1).

---

## 💻 In the code

- **Drift** — survival and mating include real randomness (`rng`); when a species is sparse,
  chance dominates and lineages fix faster (small-population drift).
- **Bottleneck** — `_mass_extinction()` kills a fraction **at random** (`EXT_KILL`), not the
  "worst"; the survivors reseed everything. The **family-tree panels** show the resulting
  diversity crash.
- **Founder effect / gene flow** — `_rescue()` brings in migrants who carry their own alleles
  and start **new lineage IDs** (`self.next_line`).
- **Nonrandom mating** — mating in `_reproduce_prey()` requires partners within `MATE_RADIUS`
  (physical location) and of the same species.
- **Lineage tracking** — each creature carries a `line` id; `h_nlines` (lines alive) and
  `h_orig` (founders remaining) drive the **"Family lines still alive"** plot.

## 🔬 Try it

1. **Watch a bottleneck.** Let the sim reach a **mass extinction** (toggle scheduling with
   **`x`**). The "Family lines still alive" line **plunges** at the dotted extinction marker —
   that's the gene pool collapsing at random.
2. **See drift in the tail.** When a species is small, watch its top family lines (bar chart)
   reshuffle quickly from chance alone, with no environmental change.
3. **Spot gene flow.** When a group gets very low, migrants arrive (narrator: *gene flow / the
   rescue effect*) and a **new** family line appears.
4. **Common descent.** Over a long run, hundreds of animals collapse onto a handful of family
   lines — read the "of N original founders, k remain" number in the info panel.

## ✅ Check yourself

<details>
<summary>1. After a catastrophe kills 75% at random, the survivors are unusually small-bodied. Is that selection?</summary>

No — if the killing was **random**, it's the **bottleneck effect** (drift), not selection. The
survivors' traits became the whole population's by chance. (§19.2)
</details>

<details>
<summary>2. Why does drift matter more right after an extinction?</summary>

Because the population is **small**, and "small populations are more susceptible to the forces
of genetic drift" — one lucky/unlucky individual is a big fraction of the gene pool. (§19.2)
</details>

<details>
<summary>3. Migrants wander in and add alleles. Which force is that, and is it always "good"?</summary>

**Gene flow** (§19.2). It isn't inherently good or bad — "not all evolution is adaptive";
gene flow and drift can introduce deleterious alleles too (§19.3).
</details>

---

[← Genes, Variation & Mutation](02-genes-variation-and-mutation.md) · [Index](README.md) · [Next: Modes of Selection & Fitness →](04-modes-of-selection-and-fitness.md)
