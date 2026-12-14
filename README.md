# SEAMS-SKEMPI: interface-chemistry records for zero-shot ΔΔG prediction

Can a frozen language model predict the effect of a point mutation on protein–protein binding, **without recalling the complex from memory**, if a program has first compiled the interface chemistry into a short text record?

This repository holds everything needed to check the numbers of that study on **SKEMPI 2.0**: the 3,945 single-point variants (313 complexes, 125 sequence clusters at 60 % identity), the text records ("cards") the model read, every prediction it made, the code that builds the cards, the scoring code, and a comparison with **FoldX 5.1, Rosetta Flex ddG and StaB-ddG** on the same variants.

> **Naming.** The experiment logs call the card variants O, B, L5, L10 and L20. The record called *SEAMS* in the accompanying manuscript is **L20** (base card + the lines of two blind observers).

## What was done, in five lines

1. Every variant becomes one card: the interface of the complex, the query site, its contacts, and the substitution, computed from the crystal structure by a program (`B`, the base card, 234 tokens on average).
2. All identifiers are masked: no PDB id, chain labels renamed, residues renumbered from a random offset, only ATOM records. The model never sees a label, a class or a real name.
3. Two **blind observers** (language-model agents that saw only 8 anonymised structures and no result) each designed extra program-computed lines. Their code, run verbatim, gives `L10` (observer 1, +8.5 lines), `L5` (its top-3 items, +3.5 lines) and `L20` (+ observer 2, +14.3 lines in total).
4. A fresh tester agent reads 99 cards per batch and writes one ΔΔG per card (numbers only, validated by a wrapper). One run per card and arm.
5. Scores use a cluster bootstrap over the 125 sequence clusters; every difference is paired.

## Headline numbers

All 3,945 variants, 95 % intervals from 2,000 cluster-bootstrap resamples (`results/original/score_lines_output.txt`):

| Card | Extra lines | Pearson | Spearman | MAE (kcal/mol) |
|---|---|---|---|---|
| O, the original run (reference) | – | 0.451 [0.395, 0.507] | 0.455 [0.410, 0.496] | 1.02 |
| B, base card | 0 | 0.522 [0.467, 0.570] | 0.506 [0.465, 0.546] | 0.98 |
| L5 | 3.5 | 0.505 [0.455, 0.556] | 0.514 [0.473, 0.554] | 0.99 |
| L10 | 8.5 | 0.522 [0.478, 0.566] | 0.529 [0.490, 0.564] | 0.98 |
| **L20** | 14.3 | **0.537 [0.491, 0.579]** | **0.535 [0.496, 0.574]** | 0.97 |

* The pre-registered primary contrast, **L10 − B**, is Pearson +0.000 [−0.020, +0.029]: the observers' lines add nothing measurable to the Pearson of the rebuilt base card. On Spearman, L20 − B is +0.029 [+0.009, +0.050].
* Most of the gain over the original run (O) comes from the rebuilt base card (B − O: Pearson +0.071 [+0.037, +0.107]); the tester model also changed, see [Limitations](docs/LIMITATIONS.md).

Against physics baselines on **the same variants** (predictions shipped with [StaB-ddG](https://github.com/LDeng0205/StaB-ddG)), Spearman:

| Variants compared | n | L20 | Flex ddG | FoldX | StaB-ddG* |
|---|---|---|---|---|---|
| covered by all three baselines | 900 | 0.475 | 0.399 | 0.473 | 0.455 |
| covered by Flex ddG and FoldX | 2,751 | 0.495 | 0.395 | 0.431 | – |

Paired L20 − Flex ddG: +0.077 [+0.025, +0.136] on the 900 and +0.100 [+0.055, +0.131] on the 2,751. Paired L20 − FoldX: +0.003 [−0.046, +0.062] on the 900 and +0.063 [+0.019, +0.103] on the 2,751. L20 − StaB-ddG: +0.021 [−0.054, +0.092] (900).
\*StaB-ddG is fine-tuned on SKEMPI training clusters and is evaluated on its held-out test clusters, so it is not zero-shot. The 900 common variants contain **no antibody–antigen and no protease–inhibitor complex** (see [docs/RESULTS.md](docs/RESULTS.md)).

## Quick start (about 10 minutes, exact)

```bash
python -m pip install -r requirements.txt        # numpy, scipy
bash scripts/fetch_external.sh                   # 4 public files, pinned commit, sha256-checked (2.3 MB)
python scripts/make_labels.py                    # ddG labels from SKEMPI; checks their sha256
make PY=python score baselines verify            # re-score everything, compare with results/original/
```

`VERIFY PASS` means every re-computed table equals the one in `results/original/` (numbers within one unit of the last printed digit). The three scoring tables were byte-identical in our runs.

## Three levels of reproduction

| Level | What it checks | Needs | Time | Exact? |
|---|---|---|---|---|
| **A. Re-score** | all tables, intervals and baseline comparisons from the stored predictions | numpy, scipy, internet for 2.3 MB | ~10 min | yes |
| **B. Rebuild the cards** | structure masking, base cards, observer lines | the SKEMPI 2.0 PDB files | seconds (3 complexes) to ~10 min (all) | base cards byte-identical; one tie-sensitive line differs, see [docs/REPRODUCE.md](docs/REPRODUCE.md) |
| **C. Re-run the testers** | the predictions themselves | Claude Code; ≈ 2.6–2.9 M output tokens per 3,945-variant arm (≈ 10.7 M for the whole study) | hours | no: one stochastic run per card |

`python scripts/tester/check_tasks.py` confirms that the 160 task files the testers read are regenerated byte for byte from the shipped cards.

## Layout

```
data/        samples, clusters, cards (.json.gz), predictions of the five arms, observers' prompts, outputs and workspaces, expected checksums
src/         ppi_iface (project library, vendored unmodified), bcards (card builder), observers (the two observer modules, verbatim)
scripts/     fetch_external.sh, make_labels.py, score_*.py, build_cards.py, selftest.py, baselines/, tester/, analysis/, verify.py
examples/    three complexes with the original outputs, for the self-test
results/     original/ (outputs of the study's runs) and reproduced/ (written by `make`, git-ignored)
docs/        PROTOCOL, RESULTS, REPRODUCE, DATA, LIMITATIONS
```

## Read next

* [docs/PROTOCOL.md](docs/PROTOCOL.md): design, masking, observers, testers, pre-registered rules, audits
* [docs/RESULTS.md](docs/RESULTS.md): every result table
* [docs/REPRODUCE.md](docs/REPRODUCE.md): commands, expected output, what is and is not exactly reproducible
* [docs/DATA.md](docs/DATA.md): files, sources, licences, what is deliberately not shipped
* [docs/LIMITATIONS.md](docs/LIMITATIONS.md): read this before citing a number

## Citation and licence

Code: MIT (see `LICENSE`). Third-party data keep their own terms (see `docs/DATA.md`). Citation: *to be added.*
