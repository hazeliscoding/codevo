# CodeEvo Study Guide 📚

> A **biology** course companion to the CodeEvo simulator. Each section teaches an
> evolution/ecology topic from OpenStax _Biology 2e_, then shows how CodeEvo lets you *see*
> it and where the relevant code lives — so you can poke the mechanism, not just read it.

This guide is **about the biology**. For the rigorous, fully-cited mechanism-by-mechanism
mapping (and an honest list of what the model does *not* claim), see
[`docs/SCIENTIFIC_BASIS.md`](../SCIENTIFIC_BASIS.md). For the **primary-literature sources**
behind each model, see [`docs/REFERENCES.md`](../REFERENCES.md).

---

## How to use this guide

Each chapter follows the same rhythm:

1. **🎯 Learning objectives** — what you should be able to do afterward.
2. **📖 Textbook map** — the matching OpenStax _Biology 2e_ section(s).
3. **🧠 Concepts** — the biology, with the textbook's definitions.
4. **💻 In the code** — where the idea lives in the simulation.
5. **🔬 Try it** — experiments to run in the app.
6. **✅ Check yourself** — questions with collapsible answers.

> [!TIP]
> Read a section, then **open the app and reproduce its claims**. The flagship is built for
> exactly this — each on/off key is a controlled experiment.
>
> ```bash
> python evolution_ecosystem.py
> ```

> [!IMPORTANT]
> The one idea to carry through every chapter: **mutation is random, but survival is not.**
> That non-random filter — repeated over generations — is natural selection. No designer,
> no goal, no foresight required.

---

## Curriculum map

| # | Section | Biology | _Biology 2e_ § |
|---|---------|---------|----------------|
| 01 | [Natural Selection & Adaptation](01-natural-selection-and-adaptation.md) | Darwin's 3 principles, fitness, adaptation, common misconceptions | 18.1 |
| 02 | [Genes, Variation & Mutation](02-genes-variation-and-mutation.md) | gene pool, alleles, mutation, sexual recombination | 18.1, 19.1 |
| 03 | [Drift, Bottlenecks & Gene Flow](03-drift-bottlenecks-and-gene-flow.md) | Hardy-Weinberg, genetic drift, bottleneck & founder effects, migration | 19.1–19.2 |
| 04 | [Modes of Selection & Fitness](04-modes-of-selection-and-fitness.md) | relative fitness; directional / stabilizing / diversifying / frequency-dependent selection | 19.3 |
| 05 | [Population Growth & Regulation](05-population-growth-and-regulation.md) | exponential vs logistic growth, carrying capacity, density-dependence, predator-prey cycles | 45.1–45.4 |
| 06 | [Communities, Niches & Coexistence](06-communities-niches-and-coexistence.md) | competitive exclusion, resource partitioning, niches, coevolution | 45.6 |
| 07 | [The Canonical Models — Proving It With Math](07-canonical-models-proving-it-with-math.md) | Wright–Fisher, Lotka–Volterra, replicator/ESS, BDM speciation; self-validation | 18.2, 19.1–19.3, 45.4, 45.6 |

---

## The big ideas (one paragraph each)

- **Selection needs three things.** Heredity, overproduction against limited resources, and
  heritable variation. Give a population those, and adaptation follows automatically — no
  designer required. → [§01](01-natural-selection-and-adaptation.md)

- **Variation is the raw material, mutation is its source.** Selection can only sort the
  alleles that exist; **mutation** is the only thing that creates *new* ones, and **sex**
  shuffles them into fresh combinations. → [§02](02-genes-variation-and-mutation.md)

- **Not all evolution is selection.** Chance (**genetic drift**), catastrophe
  (**bottlenecks**), and migration (**gene flow**) change a gene pool too — and they don't
  care what's "fit." → [§03](03-drift-bottlenecks-and-gene-flow.md)

- **Selection has modes.** It can push a trait one way (**directional**), squeeze it to the
  average (**stabilizing**), split it (**diversifying**), or favor whatever's rare
  (**frequency-dependent**). Which one you get depends on the environment. → [§04](04-modes-of-selection-and-fitness.md)

- **Populations don't grow forever.** Resources impose a **carrying capacity**; growth is
  **logistic** and oscillates around it, regulated by density-dependent forces like predation
  and competition. → [§05](05-population-growth-and-regulation.md)

- **Two species can't live the same way in the same place.** That's **competitive
  exclusion**; the escape hatch is **resource partitioning** — evolving to use different
  niches. → [§06](06-communities-niches-and-coexistence.md)

- **The maths agrees with the mechanism.** The field's canonical, equation-based models
  (Wright–Fisher, Lotka–Volterra, replicator/ESS, BDM speciation) make the same predictions the
  agent sims show — and each one **validates itself** against closed-form theory.
  → [§07](07-canonical-models-proving-it-with-math.md)

---

## A note on "species" and scope

CodeEvo models **populations evolving** — change in a gene pool over generations (_Biology 2e_
§19.1). It deliberately does **not** model:

- **the origin of life** (§18.1 notes evolution doesn't explain it either), or
- **speciation from scratch** — the two prey species are predefined and reproductively
  isolated (they never interbreed), consistent with the biological species concept (§18.2),
  but we don't watch one species *split* into two.

Those are honest boundaries, not bugs. See [`SCIENTIFIC_BASIS.md`](../SCIENTIFIC_BASIS.md) §4.

---

## Notation & terms used throughout

| Term | Meaning (per _Biology 2e_) |
|------|----------------------------|
| **allele** | one variant of a gene; each creature here is **diploid** (carries two per trait) |
| **gene pool** | all the alleles in a population (§19.1) |
| **fitness** | an individual's survival + reproduction, *relative* to the rest (§19.3) |
| **adaptation** | a heritable trait that aids survival/reproduction in the *current* environment (§18.1) |
| **genetic drift** | change in a gene pool due to **chance** (§19.2) |
| **gene flow** | alleles entering/leaving via **migration** (§19.2) |
| **bottleneck** | drift magnified by a catastrophe that kills *at random* (§19.2) |
| **carrying capacity (K)** | the max population an environment can support (§45.3) |
| **niche** | how a species acquires resources & interacts with others (§45.6) |
