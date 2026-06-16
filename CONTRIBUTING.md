# Contributing to CodeEvo

CodeEvo is a teaching project, so the bar for a change is simple: **the science
must stay honest and checkable.** Visuals can be playful; the claims behind them
cannot be wrong.

## Ground rules

1. **Every mechanism is cited.** If you add or change a model, map it to a source
   in [`docs/REFERENCES.md`](docs/REFERENCES.md) / [`REFERENCES.bib`](REFERENCES.bib)
   and (for the analytic models) to a section of OpenStax *Biology 2e* in
   [`docs/SCIENTIFIC_BASIS.md`](docs/SCIENTIFIC_BASIS.md). Prefer the **primary
   literature**, not just the textbook.
2. **Analytic models validate themselves.** The equation-based models
   (`wright_fisher.py`, `lotka_volterra.py`, `replicator_game.py`,
   `speciation.py`) print a `VALIDATION` block comparing the simulation to
   closed-form theory. New analytic behaviour needs a matching check.
3. **Don't over-claim.** Keep the honest-limits section of `SCIENTIFIC_BASIS.md`
   accurate. A model is a model.

## Development setup

```bash
python -m pip install -r requirements.txt   # numpy, matplotlib (+ recording extras)
python -m pip install pytest                # or: pip install -e ".[test]"
```

## Running the tests

The suite is headless (it forces matplotlib's `Agg` backend in
[`tests/conftest.py`](tests/conftest.py)), so it needs no display and is
CI-friendly.

```bash
python -m pytest            # run everything (~8 s)
python -m pytest tests/test_wright_fisher.py -v
```

What the tests cover:

| Test file | Checks |
|---|---|
| `test_wright_fisher.py` | neutral fixation = p₀, heterozygosity decay, Kimura selection, Hardy–Weinberg limit |
| `test_lotka_volterra.py` | conserved orbit, coexistence equilibrium, competitive exclusion |
| `test_replicator_game.py` | Hawk–Dove ESS, Prisoner's-Dilemma defection, Stag-Hunt bistability |
| `test_speciation.py` | barrier → isolation, gene flow → no speciation, drift-only divergence |
| `test_agent_models_smoke.py` | the visual sims step headless and keep their structural invariants |

Each analytic test also asserts the module's own `run_validation()` passes, so a
broken equation fails the suite, not just the on-screen demo.

## Style

- Match the surrounding code: plain NumPy + matplotlib, no new heavy deps.
- Keep parameters and their meaning in the file's header block.
- New behaviour should be **toggleable** in the ecosystem sim where it makes sense,
  so it stays a controlled experiment.

## Verifying a change headless

```bash
# PowerShell
$env:MPLBACKEND="Agg"; python wright_fisher.py    # prints the VALIDATION block
```

If the `VALIDATION` block says `ALL VALIDATIONS PASSED` and `pytest` is green, the
science is intact.
