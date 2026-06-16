# 02 · Genes, Variation & Mutation

[← Natural Selection & Adaptation](01-natural-selection-and-adaptation.md) · [Index](README.md) · [Next: Drift, Bottlenecks & Gene Flow →](03-drift-bottlenecks-and-gene-flow.md)

---

## 🎯 Learning objectives

- Define **gene pool**, **allele**, and **diploid**, and explain what selection actually acts on.
- Explain why variation must be **genetic** (heritable) to matter for evolution.
- Identify the **two sources** of genetic diversity and the **three** fitness outcomes of a
  mutation.
- Explain why turning mutation off makes adaptation **plateau** rather than vanish instantly.

## 📖 Textbook map

- _Biology 2e_ **§18.1** — sources of variation (mutation & sexual reproduction).
- _Biology 2e_ **§19.1** — gene pool, alleles, allele frequencies.

---

## 🧠 Concepts

### What selection acts on

A **gene pool** is "the sum of all the alleles in a population" (§19.1). An **allele** is one
variant of a gene. Real organisms are often **diploid** — two alleles per gene, one from each
parent. Evolution, formally, is **a change in the gene pool's composition over generations**.

Selection can only work on **heritable** variation:

> "Natural selection can only take place if there is variation … these differences must have
> some genetic basis; otherwise, the selection will not lead to change." (§18.1)

A bigger animal that's bigger only because it ate well (not because of its genes) passes on
nothing — that variation is invisible to evolution.

### Where new variation comes from

> "Genetic diversity in a population comes from two main mechanisms: **mutation** and **sexual
> reproduction**. Mutation … is the **ultimate source of new alleles**." (§18.1)

- **Mutation** creates brand-new alleles (random changes to DNA).
- **Sexual reproduction** doesn't create new alleles but **recombines** existing ones into
  new combinations each generation.

A mutation's effect on fitness is one of **three** (§18.1): **beneficial**, **deleterious**,
or **neutral** (no effect). Most are neutral or harmful; the rare beneficial one is selection's
fuel.

### Why "mutation off" ≠ "evolution off" (at first)

Turn mutation off and selection can still **sort the variation that already exists** — the
mean shifts until the helpful alleles are common and the rest are gone. Then it **plateaus**,
because nothing is making *new* variants. As §19.3 puts it, adaptation "is limited by a
population's existing genetic variability and whatever new alleles arise through mutation."

---

## 💻 In the code

- **Diploid genome** — each trait stores two alleles (`sp_a`/`sp_b` for speed, etc.); the
  expressed trait is their average (`speed_of`, `sense_of`, `size_of`).
- **Standing variation** — `founder_alleles()` seeds the first generation with a spread (a
  gaussian), so selection has raw material from step 0 (the variation **pre-exists**).
- **Recombination + mutation** — `_inherit()` picks one of each parent's two alleles at random
  (recombination), then multiplies by a gaussian whose width is `MUT` (mutation). The
  `ENABLE_MUTATION` flag sets that width to 0.
- **Sexual reproduction** — `_reproduce_prey()` pairs a female and male; the child gets one
  allele line from each (`_birth_prey`).

## 🔬 Try it

1. **Freeze mutation.** Press **`m`**. Over a long run, the trait lines stop climbing and
   **level off** — selection has used up the standing variation and can't make more.
2. **Confirm variation is pre-existing.** At step 0 the population already shows a spread of
   speeds (look at the world: some dots reach food sooner). Selection sorts *that*; it doesn't
   wait for the environment to "order" a mutation.
3. **Neutral vs. selected.** Compare `sense` and `speed` over a run. Where sense is cheap and
   not strongly favored, it wanders (a taste of **drift**, next chapter); speed under predation
   trends (selection).

## ✅ Check yourself

<details>
<summary>1. A weightlifter builds huge muscles, then has children. Do the kids inherit the muscles?</summary>

No. That variation is **non-genetic** (acquired during life), so it isn't passed on and can't
drive evolution. Selection needs a **genetic basis** (§18.1). This is also why Lamarck's
"inheritance of acquired characteristics" was discarded.
</details>

<details>
<summary>2. With mutation off, why does the trait line still move a little before flattening?</summary>

Selection keeps sorting the **standing variation** present in the founders/gene pool until the
favorable alleles dominate; then it has nothing new to act on and plateaus. Mutation is the
*ultimate* source of new alleles (§18.1, §19.3).
</details>

<details>
<summary>3. What does sexual reproduction add that mutation doesn't?</summary>

New **combinations** of existing alleles every generation — recombination explores the
existing variation faster, even though it creates no new alleles itself. (§18.1)
</details>

---

[← Natural Selection & Adaptation](01-natural-selection-and-adaptation.md) · [Index](README.md) · [Next: Drift, Bottlenecks & Gene Flow →](03-drift-bottlenecks-and-gene-flow.md)
