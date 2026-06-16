# Scientific Basis & Fidelity Check

This document does two things:

1. Shows that the project **follows the scientific process** (not just "plays a
   movie of evolution"), and gives you ready-to-run **controlled experiments**.
2. Maps **every mechanism in the simulation** to the corresponding concept in a
   standard biology textbook — *Biology 2e* (OpenStax, 2018) — with section
   numbers and definitions, so you can check the science.

All section citations below are to **Biology 2e (OpenStax)**, free at openstax.org.
Section numbers (e.g. §18.1) are the book's own. For the **primary-literature
sources** behind each model (Wright 1931, Kimura 1962, Lotka 1925, Volterra 1926,
Maynard Smith & Price 1973, the Bateson–Dobzhansky–Muller model, …), see
[`REFERENCES.md`](REFERENCES.md) and the BibTeX in [`../REFERENCES.bib`](../REFERENCES.bib).

---

## Part 1 — Following the scientific process

### The method the textbook describes (§1.1, "The Science of Biology")

Biology 2e lays out hypothesis-based science as: **observation → question →
hypothesis → prediction ("if … then …") → experiment → result → conclusion.**
Two of its points matter most for us:

> "A valid hypothesis must be testable. It should also be **falsifiable**,
> meaning that experimental results can disprove it." (§1.1)

> "Each experiment will have one or more **variables** and one or more
> **controls**. … The **control group** contains every feature of the
> experimental group except … the manipulation that the researcher
> hypothesizes." (§1.1)

A simulation is a **model**, not a wild population — but it lets us do the one
thing field biologists struggle with (§18.1 notes studies of natural selection
"are difficult to conduct, as they require analyses of several generations"):
**run controlled experiments where exactly one variable is changed.**

That is exactly what the feature toggles in `evolution_ecosystem.py` are for.
Turning one feature off while leaving everything else identical **is** the
textbook's control group.

### Ready-to-run experiments (each is a falsifiable hypothesis)

Launch `python evolution_ecosystem.py`, click the window, then use the keys.
Let each condition run a few thousand steps and read the right-hand graphs.

| # | Hypothesis (testable) | Prediction (if … then …) | How to test (the *control*) | Textbook basis |
|---|---|---|---|---|
| 1 | New adaptation needs **new variation**, and mutation is its only source. | If mutation is OFF, then traits can only shuffle the alleles that already exist and soon **plateau** — they can't keep climbing. (Selection still sorts *standing* variation for a while: §19.3, "limited by a population's existing genetic variability.") | Press **`m`**; watch the "Average SPEED" trend level off over a long run. | §18.1, §19.3 |
| 2 | **Predation** drives the prey **speed** increase (an arms race). | If predators are removed, then prey speed should stop climbing. | Press **`p`** to remove predators; compare the speed trend before/after. | §45.6 (predator-prey), §19.3 (directional selection) |
| 3 | A **varying climate** is what lets the two species coexist. | If climate is held constant, then the species' see-saw should flatten and one may dominate. | Press **`c`** to freeze climate (temp = 0). | §18.1 ("favorable … depends on current conditions"), §45.6 |
| 4 | A **catastrophe** causes a genetic **bottleneck** (loss of lineage diversity). | If an extinction occurs, then the "family lines alive" count should drop sharply and stay low. | Watch the family-tree panel across an extinction (toggle scheduling with **`x`**). | §19.2 (bottleneck effect) |
| 5 | Selection acts on **standing variation**, not on mutations "ordered" by need. | Adaptation begins immediately from the founders' existing spread, before new mutations could arise. | Observe gen-0 trait spread already present; compare exp. #1. | §18.1 ("variation … is already in a population") |

Because each toggle changes **one** variable and leaves the rest of the world
identical, any resulting difference is attributable to that variable — the
logic the textbook calls a controlled experiment (§1.1). And per §1.1, results
**support or reject** a hypothesis; they never "prove" it.

---

## Part 2 — Concept-by-concept fidelity map

### Natural selection — Darwin's three principles (§18.1)

The book states natural selection follows from three facts. The simulation
implements all three literally:

| Darwin's principle (§18.1) | In the simulation |
|---|---|
| **1. Heredity** — traits pass parent → offspring. | Each creature is **diploid**; offspring inherit one allele per trait from each parent. |
| **2. Overproduction / limited resources** → competition (Malthus). | Births outpace food; plants are finite and contested, with a carrying-capacity brake. |
| **3. Heritable variation** among offspring. | Founders carry a spread of alleles; offspring vary by **random mutation** + recombination. |

> "Natural selection … is the more prolific reproduction of individuals with
> favorable traits that survive environmental change because of those traits."
> (§18.1)

This produces what Darwin called **descent with modification** (§18.1) — the
mean trait of the *population* shifts across generations.

### The sources of variation (§18.1)

> "Genetic diversity in a population comes from two main mechanisms: **mutation**
> and **sexual reproduction**. Mutation … is the ultimate source of new
> alleles." (§18.1)

Both are modeled: random allele mutation (toggle `m`) and two-parent
recombination. The book's three mutation outcomes — **beneficial, deleterious,
neutral** (§18.1) — all occur here; `sense` drifting with little fitness effect
illustrates roughly-neutral variation.

### Adaptation depends on the *current* environment (§18.1)

> "Whether or not a trait is favorable depends on the current environmental
> conditions. The same traits are not always selected because environmental
> conditions can change."

The book's own example is a plant favoring **large leaves** in a moist climate
and **small leaves** after it dries — structurally identical to this project's
body-size-vs-climate dynamic (in `evolution_realistic.py`) and the
warm-species/cold-species turnover (in `evolution_ecosystem.py`).

### Fitness and the modes of selection (§19.3)

- **Darwinian / relative fitness** (§19.3): a creature's energy → survival →
  offspring is its realized fitness, judged relative to the rest of the population.
- **Directional selection** (§19.3, "favors phenotypes at one end of the
  spectrum"): prey/predator **speed** ratcheting upward under the arms race.
- **Frequency-dependent selection** (§19.3): negative frequency-dependence
  "increase[s] the population's genetic variability by selecting for rare" — the
  same logic that keeps two competitors coexisting (see resource partitioning).

### The five evolutionary forces (§19.1–§19.2)

The book lists the forces that change a **gene pool**: natural selection,
**genetic drift**, **gene flow**, **mutation**, and **nonrandom mating**. The
simulation contains all five:

| Force (definition from §19.2) | In the simulation |
|---|---|
| **Natural selection** — differential survival/reproduction. | Foraging, predator escape, climate tolerance, energy → breeding. |
| **Genetic drift** — "effect of chance on a population's gene pool"; "small populations are more susceptible." | Chance survival/mating; lineages drift to fixation faster when a species is sparse. |
| **Gene flow** — "flow of alleles in and out of a population due to migration." | The immigration / "rescue" events introduce new individuals (and new family lines). |
| **Mutation** — "ultimate source of new alleles." | Random per-allele mutation each birth (toggle `m`). |
| **Nonrandom mating** — incl. "physical location … not all individuals will have equal access to one another." | Mating requires partners within a radius and of the same species. |

### Catastrophes: the bottleneck effect (§19.2)

> "Natural events, such as an earthquake … that kills — at random — a large
> portion of the population, can magnify genetic drift. Known as the
> **bottleneck effect**, it results in suddenly wiping out a large portion of
> the gene pool … the survivors' genetic structure becomes the entire
> population's genetic structure."

The mass-extinction event kills a large fraction **at random** (not the "worst"
individuals) — a textbook bottleneck. The **family-tree panel** visualizes the
consequence the book describes: a collapse in lineage/gene-pool diversity, after
which the few survivors reseed everything. (New arrivals afterward are **gene
flow / founder** events, §19.2.)

### Population growth: the logistic model (§45.3)

> "This population size, which represents the maximum population size that a
> particular environment can support, is called the **carrying capacity, or K**."
> The logistic term is **(K − N)/K**.

The breeding brake in the code is `p_breed ∝ (1 − N / CARRYING)`, which **is**
the textbook's (K − N)/K factor. And as the book notes, real populations
"oscillate around [their] carrying capacity" (§45.3, the seal example) — exactly
what the population graph shows.

### Density-dependent vs. density-independent regulation (§45.4)

- **Density-dependent** factors (§45.4): "predation, inter- and intraspecific
  competition … and diseases." In the sim: predation and the carrying-capacity
  brake intensify as crowding rises.
- **Density-independent** factors (§45.4): weather/climate, which act "whether
  density is high or low." In the sim: the seasonal cold/heat mortality is
  applied per individual regardless of population size.

### Predator–prey dynamics (§45.6)

> "Populations of predators and prey … vary in cycles… the lynx (predator) and
> the snowshoe hare (prey)… the predator population lagging 1–2 years behind…"

The predator/prey populations and speeds cycle and chase each other here for the
same reasons. (The book even notes density-dependent prey fecundity contributes
to the cycle, §45.6 — which our logistic breeding also captures.)

### Two species coexisting: competitive exclusion & resource partitioning (§45.6)

This is the one we found **the hard way**, and it matches the book precisely.

> "The **competitive exclusion principle** states that two species cannot occupy
> the same niche in a habitat. … different species cannot coexist … if they are
> competing for all the same resources." (§45.6)

Early versions had both prey species eating the **same** plants — and one
*always* drove the other out, exactly as §45.6 predicts. The resolution the book
gives is the resolution we used:

> "two organisms … use [the habitat] at different times, or feed differently,
> called **resource partitioning** … [they] coexist by minimizing direct
> competition." (§45.6)

Giving each species its own food (grass vs. shrubs = different **niches**) is
textbook resource partitioning, and the two species now coexist robustly.

### Trade-offs and life history (§45.2)

The metabolic costs (bigger/faster bodies cost more energy) reflect §45.2's
point that organisms operate on an **energy budget** with **trade-offs** that
shape which strategy maximizes fitness in a given niche.

### Common descent (§18.1, §19.1)

The **family-tree / lineage tracker** makes "descent with modification" (§18.1)
and the definition of evolution as **change in a population's gene pool over
generations** (§19.1) visible: hundreds of living animals coalesce back onto a
handful of ancestral lines.

---

## Part 3 — Misconceptions the textbook flags, and how the model respects them (§18.1)

| Misconception (§18.1) | What the model actually does |
|---|---|
| "Evolution is **just a theory**." | A scientific **theory** is "thoroughly tested and verified." The sim is a falsifiable model whose predictions you can test (Part 1). |
| "**Individuals** evolve." | Individuals keep their traits for life; the sim plots the **population mean** (and lineage frequencies), which shifts only through differential reproduction. |
| "Evolution explains the **origin of life**." | It does **not**, and neither does this sim — it starts with already-reproducing organisms. (See limitations.) |
| "Organisms evolve **on purpose / toward 'better'**." | Mutations are **random and undirected**; variation **pre-exists** the need for it; the on-screen caption states this. "Evolution is not goal directed." (§18.1) |

---

## Part 4 — Scope & honest limitations

To follow the textbook *well* also means **not over-claiming**:

- **No origin of life.** Per §18.1, evolution explains change over generations,
  not abiogenesis. The model begins with living, reproducing creatures.
- **No speciation shown.** The two prey species are predefined and
  reproductively isolated (they never interbreed — consistent with the
  biological species concept of §18.2), but the model does **not** show a new
  species *forming* from one. That is §18.2's subject and a possible extension.
- **Simplified genetics.** Each trait is one diploid locus with codominant
  (averaging) alleles; real traits are usually polygenic with varied dominance
  (§12–13, §19). This is a deliberate simplification.
- **It is a model.** Parameters were tuned for stability and clarity on screen,
  not measured from a real ecosystem; the **immigration/"rescue"** events are an
  intentional floor so a feature can't vanish permanently during a demo (they do,
  however, correspond to real **gene flow**, §19.2).
- **Results support/reject, never "prove."** As §1.1 stresses, scientific
  conclusions remain open to revision.

---

## References

> **Primary literature** for every model is listed separately in
> [`REFERENCES.md`](REFERENCES.md) (with verified DOIs) and
> [`../REFERENCES.bib`](../REFERENCES.bib). The section list below is the
> course-textbook anchor.

All from **Biology 2e**, Clark, Douglas & Choi (OpenStax, Houston, 2018),
ISBN 978-1-947172-51-7, openstax.org:

- **§1.1** The Science of Biology — scientific method, hypotheses, controls, theory
- **§18.1** Understanding Evolution — natural selection, adaptation, evidence, misconceptions
- **§18.2** Formation of New Species — species concept, speciation
- **§19.1** Population Evolution — gene pool, allele frequency, Hardy-Weinberg
- **§19.2** Population Genetics — drift, bottleneck, founder effect, gene flow, mutation, nonrandom mating
- **§19.3** Adaptive Evolution — fitness; stabilizing / directional / diversifying / frequency-dependent / sexual selection
- **§45.2** Life Histories and Natural Selection — energy budgets, trade-offs, r/K selection
- **§45.3** Environmental Limits to Population Growth — exponential vs. logistic growth, carrying capacity
- **§45.4** Population Dynamics and Regulation — density-dependent vs. density-independent factors
- **§45.6** Community Ecology — predator-prey cycles, competitive exclusion, resource partitioning, niches
