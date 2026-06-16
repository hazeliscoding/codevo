# References

CodeEvo is built on standard evolutionary-biology theory. This page lists the
**primary literature** behind each model, so every mechanism can be traced to its
source rather than to a textbook paraphrase alone. Machine-readable BibTeX for all
of these lives in [`REFERENCES.bib`](../REFERENCES.bib).

> **Verification.** Every journal entry with a DOI below was checked against
> [CrossRef](https://api.crossref.org) (title, authors, volume, pages, year) using
> the citation-management workflow. Pre-DOI classics (books and 1940s journals) are
> formatted from their canonical citations. The textbook anchoring the study guide
> is OpenStax *Biology 2e* ([Clark, Douglas & Choi 2018](#OS2018)).

---

## Which source backs which model

| Model / file | Theory | Primary source(s) |
|---|---|---|
| `wright_fisher.py` | Hardy–Weinberg equilibrium | [Hardy 1908](#H1908) |
| `wright_fisher.py` | Drift & the Wright–Fisher process | [Wright 1931](#W1931) |
| `wright_fisher.py` | Selection fixation probability | [Kimura 1962](#K1962) |
| `lotka_volterra.py` | Predator–prey cycles | [Lotka 1925](#L1925); [Volterra 1926](#V1926) |
| `lotka_volterra.py` | Competitive exclusion | [Hardin 1960](#Ha1960); [MacArthur & Levins 1967](#ML1967) |
| `replicator_game.py` | ESS / animal conflict | [Maynard Smith & Price 1973](#MSP1973); [Maynard Smith 1982](#MS1982) |
| `replicator_game.py` | Replicator dynamics | [Hofbauer & Sigmund 1998](#HS1998); [Nowak 2006](#N2006) |
| `speciation.py` | Bateson–Dobzhansky–Muller incompatibilities | [Bateson 1909](#B1909); [Dobzhansky 1937](#D1937); [Muller 1942](#M1942); [Coyne & Orr 2004](#CO2004) |
| `evolution.py` | Natural selection (Darwin's argument) | [Darwin 1859](#Da1859); [Fisher 1930](#F1930) |
| `evolution_realistic.py` | Quantitative genetics & life history | [Falconer & Mackay 1996](#FM1996); [Stearns 1992](#S1992) |
| `evolution_ecosystem.py` | Multi-species / individual-based ecology | [Gotelli 2008](#G2008); [Grimm et al. 2006](#Gr2006) |
| *all* | Modelling methodology | [Otto & Day 2007](#OD2007) |
| *all* | Standard pop-gen reference | [Gillespie 2004](#Gi2004) |
| study guide | Course textbook | [OpenStax *Biology 2e* 2018](#OS2018) |

---

## Full list

### Foundational evolutionary theory
- <a id="Da1859"></a>**Darwin, C.** (1859). *On the Origin of Species by Means of Natural Selection.* John Murray, London.
- <a id="F1930"></a>**Fisher, R. A.** (1930). *The Genetical Theory of Natural Selection.* Clarendon Press, Oxford. DOI: [10.5962/bhl.title.27468](https://doi.org/10.5962/bhl.title.27468)

### Population genetics
- <a id="H1908"></a>**Hardy, G. H.** (1908). Mendelian proportions in a mixed population. *Science* **28**(706), 49–50. DOI: [10.1126/science.28.706.49](https://doi.org/10.1126/science.28.706.49)
- <a id="W1931"></a>**Wright, S.** (1931). Evolution in Mendelian populations. *Genetics* **16**(2), 97–159. DOI: [10.1093/genetics/16.2.97](https://doi.org/10.1093/genetics/16.2.97)
- <a id="K1962"></a>**Kimura, M.** (1962). On the probability of fixation of mutant genes in a population. *Genetics* **47**(6), 713–719. DOI: [10.1093/genetics/47.6.713](https://doi.org/10.1093/genetics/47.6.713)
- <a id="Gi2004"></a>**Gillespie, J. H.** (2004). *Population Genetics: A Concise Guide* (2nd ed.). Johns Hopkins University Press, Baltimore.

### Speciation (Bateson–Dobzhansky–Muller model)
- <a id="B1909"></a>**Bateson, W.** (1909). Heredity and variation in modern lights. In A. C. Seward (Ed.), *Darwin and Modern Science* (pp. 85–101). Cambridge University Press.
- <a id="D1937"></a>**Dobzhansky, T.** (1937). *Genetics and the Origin of Species.* Columbia University Press, New York.
- <a id="M1942"></a>**Muller, H. J.** (1942). Isolating mechanisms, evolution, and temperature. *Biological Symposia* **6**, 71–125.
- <a id="CO2004"></a>**Coyne, J. A. & Orr, H. A.** (2004). *Speciation.* Sinauer Associates, Sunderland, MA.

### Evolutionary game theory
- <a id="MSP1973"></a>**Maynard Smith, J. & Price, G. R.** (1973). The logic of animal conflict. *Nature* **246**(5427), 15–18. DOI: [10.1038/246015a0](https://doi.org/10.1038/246015a0)
- <a id="MS1982"></a>**Maynard Smith, J.** (1982). *Evolution and the Theory of Games.* Cambridge University Press. DOI: [10.1017/CBO9780511806292](https://doi.org/10.1017/CBO9780511806292)
- <a id="HS1998"></a>**Hofbauer, J. & Sigmund, K.** (1998). *Evolutionary Games and Population Dynamics.* Cambridge University Press. DOI: [10.1017/CBO9781139173179](https://doi.org/10.1017/CBO9781139173179)
- <a id="N2006"></a>**Nowak, M. A.** (2006). *Evolutionary Dynamics: Exploring the Equations of Life.* Harvard University Press, Cambridge, MA.

### Ecology
- <a id="L1925"></a>**Lotka, A. J.** (1925). *Elements of Physical Biology.* Williams & Wilkins, Baltimore.
- <a id="V1926"></a>**Volterra, V.** (1926). Fluctuations in the abundance of a species considered mathematically. *Nature* **118**(2972), 558–560. DOI: [10.1038/118558a0](https://doi.org/10.1038/118558a0)
- <a id="Ha1960"></a>**Hardin, G.** (1960). The competitive exclusion principle. *Science* **131**(3409), 1292–1297. DOI: [10.1126/science.131.3409.1292](https://doi.org/10.1126/science.131.3409.1292)
- <a id="ML1967"></a>**MacArthur, R. & Levins, R.** (1967). The limiting similarity, convergence, and divergence of coexisting species. *The American Naturalist* **101**(921), 377–385. DOI: [10.1086/282505](https://doi.org/10.1086/282505)
- <a id="G2008"></a>**Gotelli, N. J.** (2008). *A Primer of Ecology* (4th ed.). Sinauer Associates, Sunderland, MA.

### Quantitative genetics & life history
- <a id="FM1996"></a>**Falconer, D. S. & Mackay, T. F. C.** (1996). *Introduction to Quantitative Genetics* (4th ed.). Longman, Harlow.
- <a id="S1992"></a>**Stearns, S. C.** (1992). *The Evolution of Life Histories.* Oxford University Press, Oxford.

### Modelling methodology
- <a id="OD2007"></a>**Otto, S. P. & Day, T.** (2007). *A Biologist's Guide to Mathematical Modeling in Ecology and Evolution.* Princeton University Press.
- <a id="Gr2006"></a>**Grimm, V. et al.** (2006). A standard protocol for describing individual-based and agent-based models. *Ecological Modelling* **198**(1–2), 115–126. DOI: [10.1016/j.ecolmodel.2006.04.023](https://doi.org/10.1016/j.ecolmodel.2006.04.023)

### Course textbook
- <a id="OS2018"></a>**Clark, M. A., Douglas, M. & Choi, J.** (2018). *Biology 2e.* OpenStax, Rice University, Houston. ISBN 978-1-947172-51-7. <https://openstax.org/details/books/biology-2e>

---

*The links in the table above jump to the matching entry in the full list; the
corresponding BibTeX keys live in [`REFERENCES.bib`](../REFERENCES.bib).*
