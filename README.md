# CodeEvo 🧬

A Python **evolution simulation playground** — relearning evolutionary biology by
*implementing* it, following OpenStax _Biology 2e_. Living things forage, breed, mutate,
compete, and die on screen, and the population **evolves** in front of you — with the numbers
to prove it.

🔬 Full science map: [`docs/SCIENTIFIC_BASIS.md`](docs/SCIENTIFIC_BASIS.md) · 📚 study guide: [`docs/study-guide/`](docs/study-guide/README.md) · 📑 references: [`docs/REFERENCES.md`](docs/REFERENCES.md) · ✅ tests: `python -m pytest`

[![tests: pytest](https://img.shields.io/badge/tests-pytest-blue)](tests/) [![license: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE) [![Biology 2e](https://img.shields.io/badge/textbook-OpenStax%20Biology%202e-orange)](https://openstax.org/details/books/biology-2e)

> 🌱 **Status: three runnable models**, in increasing realism. The flagship is the
> **Ecosystem Edition** — two prey species, predators, plants, a shifting climate, mass
> extinctions, a live family-tree tracker, on/off **feature toggles** (so each idea is a
> controlled experiment), and auto-saved GIF/MP4 clips. Runs anywhere Python + matplotlib do.

## ✨ Highlights

- 🎯 **Two dependencies: numpy + matplotlib** (Pillow for GIFs, optional imageio for MP4).
  No engine, no build step — just `python evolution_ecosystem.py`.
- 🧪 **Every feature is a controlled experiment.** Toggle predators, climate, mutation,
  the 2nd species, or extinctions on/off and watch one variable's effect in isolation —
  exactly the "control group" of the scientific method (_Biology 2e_ §1.1).
- 🌡️ **A dynamic world**: a seasonal climate, regrowing food in patches, and periodic
  **mass extinctions** that bottleneck the gene pool at random.
- 🌳 **A live family tree**: every creature traces to an ancestral line; watch hundreds of
  animals coalesce back onto a handful of founders (common descent).
- 🎞️ **Auto-recording**: a GIF/MP4 clip is saved on every mass extinction (and on demand).
- 📖 **Mapped to the literature.** Every mechanism cites a section of _Biology 2e_ **and the
  primary paper behind it** (Wright 1931, Kimura 1962, Lotka 1925, Volterra 1926, Maynard
  Smith & Price 1973, the Bateson–Dobzhansky–Muller model, …) — see
  [`docs/REFERENCES.md`](docs/REFERENCES.md). The honest limits are stated too (no
  origin-of-life, no speciation-from-scratch).
- ✅ **Checked by a test suite.** The four analytic models validate against closed-form theory
  at runtime, and a headless **`pytest`** suite (`python -m pytest`) re-runs those checks plus
  smoke tests for the visual sims — so "the model is correct" is a claim CI can verify.

## 🎮 Programs & controls

Three self-contained programs, simplest → richest:

- **`evolution.py`** — the kindergarten version: a generation-by-generation **genetic
  algorithm**. Creatures with heritable `speed`, `sense`, and `size` forage; eat enough to
  survive, eat plenty to reproduce. Watch directional selection in a few minutes.
- **`evolution_realistic.py`** — a **continuous-time** agent model: diploid **sexual**
  reproduction, **aging** & overlapping generations, **probabilistic** survival, and a
  **fluctuating climate**. Body size oscillates with the seasons (balancing selection).
- **`evolution_ecosystem.py`** — the **flagship**: grass + shrubs, two prey species
  (Grazers & Browsers), Hunters, mass extinctions, a family-tree panel, live toggles, and
  auto-saved clips.

**Ecosystem live controls** (click the window first, then press a key):

| Key | Toggles | Key | Action |
|---|---|---|---|
| `p` | predators on/off | `m` | mutation on/off (watch evolution **freeze**) |
| `c` | climate on/off | `s` | save a clip right now |
| `x` | extinctions on/off | `space` | pause / resume |
| `t` | 2nd species on/off | | |

## 🔧 Prerequisites

- **Python ≥ 3.10** with **numpy** and **matplotlib**.
- For recording: **Pillow** (GIF, ships with matplotlib) and optionally **imageio** +
  **imageio-ffmpeg** (MP4).

```bash
python -m pip install numpy matplotlib pillow imageio imageio-ffmpeg
```

## 🚀 Run

```bash
python evolution_ecosystem.py     # flagship — close the window (or Esc) to stop
python evolution_realistic.py     # continuous-time model
python evolution.py               # simplest model
```

A window opens with a live world on the left and charts on the right. For the ecosystem,
press the keys above to run experiments; clips land in `recordings/`.

## 🧮 Canonical models — the analytic counterparts

The three programs above are **forward-time and individual-based**: mechanistic and visual, but
stochastic (one run is one roll of the dice). Alongside them live the field's **canonical,
equation-based models** — the ones textbooks treat as gold standards. Each one **validates
itself against the closed-form theory**, printing a `VALIDATION` block (PASS/FAIL vs. the exact
maths) to the console before it draws:

| Run | Model | What it proves | _Biology 2e_ |
|---|---|---|---|
| `python wright_fisher.py` | **Wright–Fisher** | the canonical population-genetics model — drift + selection + mutation on allele frequencies; reproduces Hardy–Weinberg, neutral fixation = p₀, heterozygosity decay `(1−1/2N)ᵗ`, Kimura's selection formula, and **mutation–selection balance with dominance** (`q̂=u/s` additive, `√(u/s)` recessive) | §19.1–19.2 |
| `python coalescent.py` | **The coalescent** | Wright–Fisher run **backward in time** — a sample's genealogy; validates `E[T_MRCA]=2(1−1/n)`, tree length `2·H₍ₙ₋₁₎`, and Watterson's segregating sites. The analytic twin of the family-tree tracker | §19.1–19.2 |
| `python quant_genetics.py` | **Breeder's equation** | quantitative (polygenic) traits — selection response **`R = h²S`**, selection intensity, and a zero-heritability control where selection on noise does nothing | §19.3, §12–13 |
| `python mullers_ratchet.py` | **Muller's ratchet** | why **sex** exists — asexual deleterious-mutation load ratchets upward (Haigh's `n₀=N·e^(−U/s)`) while recombination holds the line | §18.1, §19.2 |
| `python lotka_volterra.py` | **Lotka–Volterra** | predator–prey cycles (with a conserved orbit) and competition → coexistence vs. **competitive exclusion** — the analytic twin of the ecosystem sim | §45.4, §45.6 |
| `python replicator_game.py` | **Replicator dynamics / ESS** | evolutionary game theory — convergence to the **evolutionarily stable strategy** (hawk–dove x\*=V/C), defection in the Prisoner's Dilemma, bistability in the Stag Hunt | §19.3 |
| `python speciation.py` | **Allopatric speciation (BDM)** | the gap the sims skip — one species **splits into two** when a barrier stops gene flow; gene flow prevents it, and **secondary contact** shows selection (s>m) holding divergence | §18.2 |

These are where "is the model right?" gets a rigorous answer: the simulation and the theorem
agree, on screen and in the console.

## 📚 Learn the biology

CodeEvo ships a **study guide** in [`docs/study-guide/`](docs/study-guide/README.md): a
course-style set of notes (OpenStax _Biology 2e_) that pairs each concept with an
**experiment to run in the app**.

Natural selection & adaptation · Genes, variation & mutation · Drift, bottlenecks & gene flow ·
Modes of selection & fitness · Population growth & regulation · Communities, niches & coexistence.

For the rigorous, fully-cited mechanism-by-mechanism mapping (and the model's honest limits),
see [`docs/SCIENTIFIC_BASIS.md`](docs/SCIENTIFIC_BASIS.md).

## 🧪 Verify (the science is checkable)

This repo treats "is the model correct?" as a question with a runnable answer.

**1. The analytic models check themselves.** Run any of them and a `VALIDATION` block compares
the simulation to closed-form theory and prints PASS/FAIL before drawing:

```bash
# PowerShell:  $env:MPLBACKEND="Agg"; python wright_fisher.py
MPLBACKEND=Agg python wright_fisher.py     # -> "ALL VALIDATIONS PASSED"
```

**2. A headless test suite re-runs those checks** (plus smoke tests that step the visual sims
without a display). No GUI required — `tests/conftest.py` forces matplotlib's `Agg` backend:

```bash
python -m pip install pytest      # or: pip install -e ".[test]"
python -m pytest                  # 35 tests, ~12 s
```

| Suite | Asserts |
|---|---|
| `test_wright_fisher.py` | neutral fixation = p₀ · heterozygosity decay · Kimura selection · HW limit · mutation–selection balance & dominance |
| `test_coalescent.py` | E[T_MRCA]=2(1−1/n) · tree length 2·H₍ₙ₋₁₎ · Watterson segregating sites |
| `test_quant_genetics.py` | breeder's equation R/S = h² · zero-heritability control · selection intensity |
| `test_mullers_ratchet.py` | Haigh equilibrium n₀=N·e^(−U/s) · ratchet clicks upward · sex resists |
| `test_lotka_volterra.py` | conserved orbit · coexistence equilibrium · competitive exclusion |
| `test_replicator_game.py` | Hawk–Dove ESS · PD defection · Stag-Hunt bistability |
| `test_speciation.py` | barrier → isolation · gene flow → none · drift-only divergence · secondary contact |
| `test_agent_models_smoke.py` | the visual sims step headless, keep their invariants, report realized h² |

**3. The study guide is a manual test plan too.** Each "🔬 Try it" section is a falsifiable
prediction you reproduce in the app (e.g. *mutation off → traits plateau*).

## 🗂️ Layout

| Path | Role |
| ---- | ---- |
| `evolution.py` | Simplest model — discrete-generation genetic algorithm. |
| `evolution_realistic.py` | Continuous-time agent model — sexual reproduction, aging, climate. |
| `evolution_ecosystem.py` | Flagship — two species, predators, extinctions, lineage, toggles, recording. |
| `wright_fisher.py` | Canonical population genetics — drift/selection/mutation, mutation–selection balance & dominance, self-validated. |
| `coalescent.py` | Genealogy backward in time — T_MRCA, tree length, segregating sites (Kingman/Watterson). |
| `quant_genetics.py` | Quantitative genetics — the breeder's equation R = h²S on polygenic traits. |
| `mullers_ratchet.py` | The evolution of sex — asexual mutation load ratchets up while recombination resists. |
| `lotka_volterra.py` | Canonical ecology — predator–prey & competition equations (coexistence vs. exclusion). |
| `replicator_game.py` | Evolutionary game theory — replicator dynamics & the ESS (hawk–dove, PD, stag hunt). |
| `speciation.py` | Allopatric speciation (BDM) — splitting, gene flow, and secondary contact. |
| `docs/SCIENTIFIC_BASIS.md` | Every mechanism mapped to _Biology 2e_, plus the scientific method & limits. |
| `docs/REFERENCES.md` · `REFERENCES.bib` | Primary-literature bibliography; which paper backs which model. |
| `docs/study-guide/` | Course-style biology notes, each paired with an in-app experiment. |
| `tests/` | Headless `pytest` suite — validates the analytic models against theory. |
| `CITATION.cff` · `LICENSE` · `pyproject.toml` | Citation metadata, MIT license, packaging/repro info. |
| `recordings/` | Auto-saved GIF/MP4 clips (created on first extinction). |

## 📑 References & reproducibility

- **Primary literature.** Each model is traced to its seminal source in
  [`docs/REFERENCES.md`](docs/REFERENCES.md), with machine-readable BibTeX in
  [`REFERENCES.bib`](REFERENCES.bib). Journal DOIs were verified against CrossRef.
- **Reproducible environment.** Pin deps with `pip install -r requirements.txt`, or install the
  project with `pip install -e ".[test]"` (see [`pyproject.toml`](pyproject.toml)). Tested on
  Python 3.10–3.13 with NumPy ≥ 1.23 and matplotlib ≥ 3.6. The analytic models use fixed RNG
  seeds, so the `VALIDATION` blocks and tests are deterministic.
- **License.** [MIT](LICENSE).

## 📝 Citing CodeEvo

If CodeEvo helps your teaching or research, cite it via [`CITATION.cff`](CITATION.cff) (GitHub's
"Cite this repository" button reads it automatically). Please also cite the underlying primary
sources and OpenStax _Biology 2e_ as listed in [`docs/REFERENCES.md`](docs/REFERENCES.md).

---

_Built to be poked. Read a study-guide section, then open the app and try to make it lie._
