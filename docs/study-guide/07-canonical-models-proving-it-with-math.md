# 07 · The Canonical Models — Proving It With Math

[← Communities, Niches & Coexistence](06-communities-niches-and-coexistence.md) · [Index](README.md)

---

> The first six chapters watched evolution **emerge** from individual creatures. This one steps
> back to the equation-based models that the field treats as gold standards — and that this repo
> **checks itself against**. Each program prints a `VALIDATION` block (PASS/FAIL vs. the exact
> maths) before it draws, and a `pytest` suite re-runs those checks. This is where "is the model
> right?" gets a rigorous answer.

## 🎯 Learning objectives

- Explain why a **forward-time agent sim** and a **closed-form model** are two views of the same
  biology, and what each is good for.
- State the prediction each canonical model makes and how it is **validated**:
  Wright–Fisher, Lotka–Volterra, replicator/ESS, and the BDM speciation model.
- Connect each model to its **primary source** and to the matching study-guide chapter.

## 📖 Textbook & literature map

- _Biology 2e_ **§19.1–19.2** (population genetics), **§19.3** (fitness, frequency-dependence),
  **§18.2** (speciation), **§45.4 / §45.6** (population & community ecology).
- **Primary literature** for every model: [`../REFERENCES.md`](../REFERENCES.md).

---

## 🧠 Concepts

### Two ways to model the same thing

| | Agent-based sims (`evolution*.py`) | Analytic models (this chapter) |
|---|---|---|
| Time | forward, individual by individual | equations / iterated maps |
| Output | one **stochastic** run (a roll of the dice) | exact predictions (+ stochastic versions) |
| Strength | mechanistic, visual, surprising | provable, checkable, general |
| Risk | "is this just a pretty animation?" | "is this just abstract maths?" |

CodeEvo runs **both** and shows they agree. The agent sims make the mechanism tangible; the
canonical models prove the behaviour is exactly what theory requires.

### Wright–Fisher — population genetics you can prove · `wright_fisher.py`

Track **one gene** with two alleles in a population of `N` diploids (so `2N` gene copies). Each
generation draws the next gene pool at random — that binomial draw **is** genetic drift. Dial
`N` and you span the whole field:

- `N → ∞`: no drift → allele frequencies freeze → that's **Hardy–Weinberg** (chapter [03](03-drift-bottlenecks-and-gene-flow.md)).
- small `N`: strong drift → fast fixation/loss → why "small populations feel drift more" (§19.2).

**Validated against** three closed-form results: neutral fixation probability = starting
frequency $p_0$ (Wright 1931); heterozygosity decay $H_t = H_0(1-\tfrac{1}{2N})^t$; and the
selection fixation probability (Kimura 1962):

$$P_\text{fix} = \frac{1 - e^{-4Nsp_0}}{1 - e^{-4Ns}}.$$

It also validates **mutation–selection balance** — a deleterious allele fed by mutation settles
at $\hat q = u/s$ (additive), but a **recessive** one hides from selection in heterozygotes and
reaches $\hat q = \sqrt{u/s}$, far higher (Haldane 1927).

### The coalescent — genealogy backward in time · `coalescent.py`

Wright–Fisher run **in reverse**: take a sample of $n$ gene copies alive today and trace their
lines up the page until they meet at a single common ancestor — the analytic twin of the
ecosystem's family-tree tracker. While $k$ lines remain, the wait to the next merger is
exponential with rate $\binom{k}{2}$ (Kingman 1982). **Validated against** $E[T_\text{MRCA}] =
2(1-\tfrac1n)$ (the root *saturates* as you add samples), total tree length $2H_{n-1}$ (it keeps
growing like $\ln n$), and Watterson's segregating-sites count $E[S]=\theta H_{n-1}$.

### The breeder's equation — selection on polygenic traits · `quant_genetics.py`

Most real traits are **quantitative**: many loci plus environmental noise. Select the top
fraction of a population and the mean shifts by the **breeder's equation** $R = h^2 S$ — you
only pass on the *heritable* part of the edge you select for. **Validated against** $R/S = h^2$
across heritabilities and selection intensities, and a **zero-heritability control** where
hammering on a trait that is pure environmental noise produces *no* response at all
(Lush 1937; Falconer & Mackay 1996).

### Muller's ratchet — why sex exists · `mullers_ratchet.py`

Deleterious mutations only ever *add*. In an **asexual** lineage the least-mutated class, once
lost to drift, can never be rebuilt — so the minimum load ratchets irreversibly upward and mean
fitness slides (Muller 1964; Felsenstein 1974). **Sex escapes it**: recombination reassembles
clean genomes. **Validated against** Haigh's equilibrium clean-class size $n_0 = N\,e^{-U/s}$,
the monotone upward staircase of the asexual minimum load, and the sexual population holding
steady at $U/s$.

### Lotka–Volterra — predator–prey & competition · `lotka_volterra.py`

The analytic twin of the **ecosystem** sim. Two classic systems:

- **Predator–prey** cycles with a **conserved orbit** $V(x,y)$ — predators lag prey, forever
  circling (chapter [05](05-population-growth-and-regulation.md)).
- **Competition** between two species: depending on the competition coefficients you get
  **coexistence** or **competitive exclusion** (chapter [06](06-communities-niches-and-coexistence.md)).

**Validated against**: conservation of $V$ along the orbit, the time-average identity
($\langle x\rangle = x^*$), the coexistence equilibrium, and one species driven extinct under
exclusion (Lotka 1925; Volterra 1926; Hardin 1960).

### Replicator dynamics & the ESS — evolutionary game theory · `replicator_game.py`

When your fitness depends on **what everyone else is doing**, you need game theory. The
**replicator equation** grows strategies in proportion to how much they beat the average:

$$\dot{x} = x\,(1-x)\,\big(W_\text{1}(x) - W_\text{2}(x)\big).$$

Three games, three fates: **Hawk–Dove** settles on the **evolutionarily stable strategy**
$x^\* = V/C$ (negative frequency-dependence — the "favor the rare" logic of §19.3);
**Prisoner's Dilemma** collapses to defection; **Stag Hunt** is **bistable**. Validated against
all three analytic predictions (Maynard Smith & Price 1973; Maynard Smith 1982).

### Allopatric speciation (BDM) — the gap the sims skip · `speciation.py`

Chapters 01–06 and the agent sims model **populations evolving**, not new species **forming**.
This model fills that gap (chapter-by-chapter note in [README §scope](README.md#a-note-on-species-and-scope)).
Split one population with a **geographic barrier**; the two halves accumulate different fixed
differences, and the number of **incompatible gene pairs** grows like $\binom{k}{2}$ — so hybrid
fitness falls and **reproductive isolation** rises. Add **gene flow** and it never happens.

**Validated against**: barrier → isolation climbs to completion; gene flow → no speciation;
and a sanity check that drift **alone** still diverges isolated demes (Bateson 1909;
Dobzhansky 1937; Muller 1942; Coyne & Orr 2004).

---

## 💻 In the code

- Every model has a `run_validation()` (or `validate()`) that prints PASS/FAIL **before** any
  plot. Run headless to see just the numbers:
  ```bash
  # PowerShell:  $env:MPLBACKEND="Agg"; python wright_fisher.py
  MPLBACKEND=Agg python lotka_volterra.py
  ```
- The same checks are asserted by the test suite (`tests/test_wright_fisher.py`, etc.), so a
  broken equation fails CI, not just the demo:
  ```bash
  python -m pytest
  ```

## 🔬 Try it

1. **Turn drift up.** In `wright_fisher.py` set `N = 20`, then `N = 5000`, and re-run. Watch the
   spaghetti plot rush to fixation when `N` is small and barely move when it's large — drift
   strength is all about `N` (§19.2).
2. **Break conservation.** In `lotka_volterra.py` make the RK4 step `PP_DT` large (e.g. `0.2`).
   The predator–prey orbit spirals and the conserved quantity $V$ drifts — a numerical artifact,
   and exactly why the validation tolerance exists.
3. **Find the ESS basin.** In `replicator_game.py` run the Stag Hunt from several starting
   frequencies; locate the threshold that decides all-Stag vs. all-Hare.
4. **Stop a speciation.** In `speciation.py` raise the migration rate `M_GENEFLOW`; watch
   isolation flatten to zero — gene flow homogenizes the demes (§18.2).

## ✅ Check yourself

<details>
<summary>1. The ecosystem sim showed predator–prey cycles once and not the next run. Is the model wrong?</summary>

No — the agent sim is **stochastic**, so any single run is one roll of the dice. The
**deterministic** Lotka–Volterra model shows the cycles are the underlying expectation; both are
valid views (Lotka 1925; Volterra 1926).
</details>

<details>
<summary>2. Why does Hardy–Weinberg fall out of Wright–Fisher "for free"?</summary>

Hardy–Weinberg is just Wright–Fisher with the randomness turned off (`N → ∞`): no drift, no
other forces → allele frequencies don't change. It's the null hypothesis of evolution (§19.1).
</details>

<details>
<summary>3. The agent sims never make a new species. Does the project claim speciation can't be modeled?</summary>

No — that's an **honest scope limit** of the agent sims, and `speciation.py` models it
explicitly with the Bateson–Dobzhansky–Muller mechanism (§18.2). See the scope note in the
[study-guide index](README.md#a-note-on-species-and-scope).
</details>

---

[← Communities, Niches & Coexistence](06-communities-niches-and-coexistence.md) · [Index](README.md)
