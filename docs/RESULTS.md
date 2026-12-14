# Results

Every table below is copied from a file in `results/original/` (the outputs of the study's runs); the script that produces it is named. Intervals are 95 % cluster-bootstrap intervals over the 125 sequence clusters; `*` = the interval of a paired difference excludes 0. No multiplicity correction anywhere.

## 1. Round 1: the blind-design card against the original run
`scripts/score_round1.py` → `score_blind_output.txt`

| | n | Pearson | Spearman | MAE |
|---|---|---|---|---|
| O, original run | 3,945 | 0.451 [0.395, 0.507] | 0.455 [0.410, 0.496] | 1.02 |
| D (= L10), base card + observer 1 | 3,945 | 0.522 [0.478, 0.566] | 0.529 [0.490, 0.564] | 0.98 |
| **D − O** | | **+0.072 [+0.042, +0.102] \*** | +0.074 [+0.051, +0.099] \* | −0.045 [−0.066, −0.028] \* |

Control run, 1,000 random variants, base card alone (B):

| | Pearson | Spearman | MAE |
|---|---|---|---|
| O | 0.500 [0.430, 0.571] | 0.481 [0.431, 0.535] | 0.96 |
| B | 0.571 [0.472, 0.640] | 0.539 [0.478, 0.598] | 0.91 |
| D | 0.555 [0.492, 0.621] | 0.551 [0.494, 0.607] | 0.92 |
| B − O | +0.070 [+0.009, +0.119] \* | +0.058 [+0.028, +0.091] \* | −0.050 \* |
| **D − B** | **−0.016 [−0.065, +0.051]** | +0.012 [−0.032, +0.058] | +0.005 |

Reading: the improvement over the original run is real and comes from the rebuilt base card (B − O), not from the observer's lines (D − B ≈ 0, with a resolution of about ±0.06 on 1,000 variants). The 1,000 control variants are easier than average (O scores 0.500 there, 0.451 on all).

## 2. Round 2: 0, 5, 10 and 20 lines on all 3,945 variants
`scripts/score_arms.py` → `score_lines_output.txt` (the pre-registered analysis)

| Arm | Extra lines | Pearson | Spearman | MAE |
|---|---|---|---|---|
| O | – | 0.451 [0.395, 0.507] | 0.455 [0.410, 0.496] | 1.02 [0.85, 1.20] |
| B | 0 | 0.522 [0.467, 0.570] | 0.506 [0.465, 0.546] | 0.98 [0.80, 1.15] |
| L5 | 3.5 | 0.505 [0.455, 0.556] | 0.514 [0.473, 0.554] | 0.99 [0.81, 1.17] |
| L10 | 8.5 | 0.522 [0.478, 0.566] | 0.529 [0.490, 0.564] | 0.98 [0.80, 1.16] |
| L20 | 14.3 | 0.537 [0.491, 0.579] | 0.535 [0.496, 0.574] | 0.97 [0.80, 1.15] |

| Paired difference | ΔPearson | ΔSpearman | ΔMAE |
|---|---|---|---|
| **L10 − B (primary, pre-registered)** | **+0.000 [−0.020, +0.029]** | +0.023 [+0.001, +0.045] \* | −0.002 [−0.018, +0.013] |
| L5 − B | −0.017 [−0.056, +0.024] | +0.008 [−0.015, +0.032] | +0.008 [−0.007, +0.023] |
| L20 − B | +0.015 [−0.005, +0.041] | +0.029 [+0.009, +0.050] \* | −0.010 [−0.022, +0.000] |
| L20 − L10 | +0.014 [−0.006, +0.031] | +0.006 [−0.008, +0.021] | −0.008 [−0.022, +0.005] |
| L10 − L5 | +0.017 [−0.010, +0.044] | +0.015 [−0.012, +0.039] | −0.010 [−0.025, +0.006] |
| B − O (reference) | +0.071 [+0.037, +0.107] \* | +0.051 [+0.031, +0.072] \* | −0.043 [−0.060, −0.028] \* |

* Trend (exploratory, 4 points): Pearson +0.014 per 10 extra lines [+0.004, +0.026].
* The predictions of the four cards correlate 0.81–0.87 with each other.
* The L5 arm is observer 1's own top-3 ranking, not chosen by outcome. A ridge regression on the card numbers (below) finds no information in those three items beyond the base numbers (ΔPearson −0.005 [−0.024, +0.011]); the gain in the full set comes from items 5–8.

### Exploratory (post hoc) — `scripts/score_arms_extra.py` → `score_lines_extra_output.txt`

Averaging predictions (Pearson, all 3,945):

| | Pearson | − L20 | − B |
|---|---|---|---|
| mean(B, L10) | 0.546 [0.493, 0.592] | +0.010 [−0.011, +0.025] | +0.024 [+0.013, +0.036] |
| mean(L10, L20) | 0.547 [0.502, 0.589] | +0.010 [+0.002, +0.019] | +0.025 [+0.008, +0.048] |
| mean(B, L5, L10, L20) | 0.555 [0.503, 0.600] | +0.018 [+0.005, +0.029] | +0.032 [+0.015, +0.054] |

An average of several cards beats any single card; this mixes less run noise with complementary information and does not separate the two. It is not a single card and costs one tester run per card.

By SKEMPI class (Pearson):

| Class | n | clusters | B | L5 | L10 | L20 | L10 − B | L20 − B |
|---|---|---|---|---|---|---|---|---|
| other | 2,034 | 100 | 0.513 | 0.510 | 0.532 | 0.531 | +0.020 [−0.004, +0.043] | +0.018 [−0.006, +0.040] |
| protease–inhibitor | 926 | 7 | 0.550 | 0.526 | 0.555 | 0.579 | +0.005 [−0.019, +0.038] | +0.029 [+0.001, +0.070] |
| antibody–antigen | 539 | 14 | 0.463 | 0.500 | 0.504 | 0.525 | +0.041 [+0.016, +0.070] | +0.062 [+0.027, +0.104] |
| TCR–pMHC | 434 | 4 | 0.385 | 0.366 | 0.408 | 0.400 | +0.022 [+0.005, +0.060] | +0.014 [−0.003, +0.098] |

The extra lines help most on antibody–antigen complexes. Each class has only 4–100 clusters; treat this as a hypothesis.

The two halves of B (the 1,000 control and the later 2,945) agree on the contrasts; the 1,000 are simply easier (B Pearson 0.571 against 0.506).

### Agent-free information check — `scripts/analysis/ridge_lines_curve.py` → `ridge_lines_curve_output.txt`

Ridge regression and gradient boosting on the numbers parsed from the cards, leave-cluster-out, 5 folds (labels are used, so this measures information content only):

| Feature set | Ridge Pearson | Ridge Spearman |
|---|---|---|
| base card numbers | 0.470 | 0.515 |
| + observer 1 items 1–3 (L5) | 0.465 | 0.525 |
| + observer 1 all items (L10) | 0.499 | 0.555 |
| + observer 2 (L20) | 0.509 | 0.561 |

Ridge gains over the base numbers: L10 +0.029 [+0.007, +0.054], L20 +0.039 [+0.018, +0.059] (Pearson). Gradient boosting shows no gain (L20 − base −0.005 [−0.029, +0.018]). For L20 the language model captured about 40 % of the ridge gain in Pearson (L20 − B +0.015 against ridge +0.039).

## 3. Against Flex ddG, FoldX and StaB-ddG
`scripts/baselines/*.py` → the `*_output.txt` files with the same names. Baseline predictions are those shipped in [LDeng0205/StaB-ddG](https://github.com/LDeng0205/StaB-ddG) at commit `b19a5d72637a6b581b16f38af39383658e5ae1a5`.

### Which variants are shared (`overlap_audit_output.txt`)

| File | Contents | Single-point variants | In our 3,945 | Covers our 3,945 |
|---|---|---|---|---|
| StaB-ddG.csv | held-out test clusters only | 944 | 909 (96.3 %) | 23.0 % |
| foldx.csv | training and test clusters | 3,038 | 2,879 (94.8 %) | 73.0 % |
| flexddg.csv | training and test clusters | 2,910 | 2,751 (94.5 %) | 69.7 % |
| in all three files | | 935 | 900 | |

FoldX and Flex ddG need no training set (fixed energy functions); the train/test split in their files only reflects the split StaB-ddG, a learned model, was trained and evaluated on. StaB-ddG's README states that its final checkpoint is fine-tuned on stability and SKEMPI binding data and that `StaB-ddG.csv` holds test-split predictions.

The 900 common variants come from StaB-ddG's 20 test clusters (81 PDB entries) and are **578 other + 322 TCR–pMHC, 0 antibody–antigen, 0 protease–inhibitor** (all 3,945: 52 % / 23 % / 14 % / 11 %). Our own pipeline lost 246 variants (27 complexes) after the row filter; they hold 158 of the 159 Flex/FoldX single-point variants that the baselines have and we lack.

### The same 900 variants (`compare_baselines_output.txt`)

| Method | Spearman | Pearson† |
|---|---|---|
| Flex ddG | 0.399 [0.333, 0.459] | 0.396 [0.339, 0.464] |
| FoldX | 0.473 [0.400, 0.527] | 0.387 [0.318, 0.462] |
| StaB-ddG (fine-tuned on SKEMPI) | 0.455 [0.384, 0.521] | 0.441 [0.381, 0.503] |
| **L20** | **0.475 [0.417, 0.532]** | **0.407 [0.353, 0.478]** |
| B | 0.424 [0.371, 0.467] | 0.374 [0.325, 0.433] |
| O | 0.335 [0.276, 0.384] | – |

| Paired difference | ΔSpearman | ΔPearson† |
|---|---|---|
| **L20 − Flex ddG** | **+0.077 [+0.025, +0.136] \*** | +0.011 [−0.039, +0.070] |
| L20 − FoldX | +0.003 [−0.046, +0.062] | +0.020 [−0.034, +0.092] |
| L20 − StaB-ddG | +0.021 [−0.054, +0.092] | −0.034 [−0.110, +0.044] |
| B − Flex ddG | +0.025 [−0.032, +0.084] | |
| B − FoldX | −0.049 [−0.091, +0.002] | |
| O − FoldX | −0.137 [−0.201, −0.074] \* | |
| O − StaB-ddG | −0.119 [−0.195, −0.045] \* | |

† One variant (`1OGA_ABC_DE`, `SE95A`, label −0.02) gets a Flex ddG prediction of 139.4 kcal/mol and alone drags Flex's Pearson from 0.396 to 0.122 on these 900. The Pearson columns drop that variant for every method (`pearson_without_outlier_output.txt`, post hoc); Spearman is rank-based and unaffected.

### More variants, fewer baselines

| Set | n (clusters) | L20 | Baseline | ΔSpearman (L20 − baseline) |
|---|---|---|---|---|
| covered by Flex ddG | 2,751 (94) | 0.495 | Flex ddG 0.395 | **+0.100 [+0.055, +0.131] \*** |
| covered by FoldX | 2,879 (95) | 0.495 | FoldX 0.428 | **+0.067 [+0.025, +0.107] \*** |
| covered by StaB-ddG | 909 (30) | 0.476 | StaB-ddG 0.455 | +0.021 [−0.054, +0.091] |
| Flex ∩ FoldX, antibody–antigen | 381 (15) | 0.537 | FoldX 0.315 / Flex 0.411 | +0.222 [+0.119, +0.293] \* (FoldX); +0.126 [−0.033, +0.219] (Flex) |

Mean within-complex Spearman, complexes with ≥ 10 variants inside the Flex ∩ FoldX set (69 complexes, 2,263 variants): L20 0.498 [0.451, 0.549], FoldX 0.446, Flex ddG 0.406, B 0.427, O 0.356; L20 − FoldX +0.051 [+0.015, +0.089] \*, L20 − Flex ddG +0.092 [+0.036, +0.149] \*; B − FoldX −0.019 [−0.057, +0.022].

### Summary

* L20 ranks variants better than Flex ddG on every set where it was tested except antibody–antigen alone (interval includes 0), and than FoldX on the larger sets; on the 900 variants that StaB-ddG also covers it ties with FoldX and StaB-ddG.
* The base card alone (B) does not beat FoldX within complexes; the observer lines are what lifts L20 above it. The original card (O) is significantly below FoldX and StaB-ddG on the common variants.
* An earlier comparison used an in-house FoldX 5.1 run with a different configuration; its per-variant predictions no longer exist, so it is not part of this repository (see [LIMITATIONS](LIMITATIONS.md)).
