# 01 · Natural Selection & Adaptation

[Index](README.md) · [Next: Genes, Variation & Mutation →](02-genes-variation-and-mutation.md)

---

## 🎯 Learning objectives

- State **Darwin's three principles** and explain why selection follows from them.
- Define **adaptation** and **fitness**, and explain why a "good" trait is only good in a
  *particular* environment.
- Explain **descent with modification** — and why it's *populations*, not individuals, that
  evolve.
- Spot and rebut the four common **misconceptions** about evolution.

## 📖 Textbook map

- _Biology 2e_ **§18.1** — Understanding Evolution (natural selection, adaptation, evidence,
  misconceptions).

---

## 🧠 Concepts

### The mechanism in one sentence

> "Natural selection … is the more prolific reproduction of individuals with favorable traits
> that survive environmental change because of those traits." (§18.1)

Darwin argued it is the **inevitable** outcome of three facts that hold in any population:

1. **Heredity** — offspring resemble parents (traits are passed on).
2. **Overproduction** — more offspring are born than resources can support, so there is
   **competition** to survive (Darwin got this from Malthus).
3. **Variation** — offspring differ, and some of that difference is **heritable**.

Put those together and the variants that happen to compete better leave more offspring, so
their traits become more common next generation. Darwin called this **descent with
modification**, and it is "the only mechanism known for adaptive evolution" (§18.1).

### Adaptation is relative to the current environment

An **adaptation** is "a heritable trait that helps an organism's survival and reproduction in
its present environment" (§18.1). Crucially:

> "Whether or not a trait is favorable depends on the **current** environmental conditions.
> The same traits are not always selected because environmental conditions can change." (§18.1)

The textbook's own example: a plant favors **large** leaves in a wet climate (more sun) but
**small** leaves after it dries out (less water lost). Same lineage, opposite "best" trait —
because the environment moved.

### 🚫 Four misconceptions (§18.1)

| Myth | Reality |
|---|---|
| "It's *just* a theory." | In science a **theory** is a thoroughly tested explanation (like the theory of gravity). |
| "**Individuals** evolve." | Individuals keep their traits for life; the **population's average** shifts via differential reproduction. |
| "It explains the **origin of life**." | It does not — only how life **changes** once reproduction exists. |
| "It's **goal-directed** / makes things 'better'." | "Evolution is not goal directed." Variation is random and **pre-exists** the need for it. |

---

## 💻 In the code

All three principles are literally present in `evolution_ecosystem.py`:

- **Heredity** — offspring are built by `_birth_prey()` / `_inherit()`, copying parental
  alleles (`sp_a/sp_b`, …).
- **Overproduction vs. limited resources** — births outpace the finite, regrowing plants
  (`_regen_food`, `FOOD_CAP`), and a carrying-capacity brake throttles breeding.
- **Heritable variation** — founders start with a spread of alleles (`founder_alleles`), and
  offspring vary via mutation in `_inherit()`.

The charts plot the **population mean** trait (`h_vg`, `h_vb`, …) — never an individual —
because, per §18.1, that's what "evolves."

## 🔬 Try it

Run `python evolution_ecosystem.py` and watch the **"Average SPEED evolving"** panel.

1. **See descent with modification.** Over a few thousand steps, mean prey speed climbs from
   ~1.0 upward. No individual got faster — faster ones simply left more offspring.
2. **"Better" is local.** Watch the **body-size** story in `evolution_realistic.py`: size
   rises in cold spells and falls in warm ones. There is no globally "best" size — only a
   best-for-right-now, exactly the textbook's leaf example.
3. **No designer.** Read the caption along the bottom of the window. Then press **`m`** to
   freeze mutation (next chapter) and confirm nothing is "trying" to improve.

## ✅ Check yourself

<details>
<summary>1. A creature is born faster than its siblings and has more offspring. Did it "evolve"?</summary>

No — *it* didn't evolve; it just had higher **fitness**. Evolution is the change in the
**population's** average over generations that results from many such events. (§18.1, "Individuals Evolve")
</details>

<details>
<summary>2. Why isn't there a single "best" body size in the simulation?</summary>

Because favorability depends on the **current** environment. Big bodies survive cold but cost
more energy in warmth, so the optimum shifts as the climate cycles. "The same traits are not
always selected because environmental conditions can change." (§18.1)
</details>

<details>
<summary>3. Someone says "the simulation proves evolution." What's the careful phrasing?</summary>

Science doesn't "prove"; it **supports or rejects** hypotheses (§1.1). The model *demonstrates*
that Darwin's three principles are **sufficient** to produce adaptation — and its predictions
are testable with the toggles.
</details>

---

[Index](README.md) · [Next: Genes, Variation & Mutation →](02-genes-variation-and-mutation.md)
