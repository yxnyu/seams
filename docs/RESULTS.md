# SEAMS L20 results

## What can be checked here

The [551 antibody–antigen cases](../cases/SEAMS_antibody_cases.csv) give **Spearman ρ = 0.555** for L20 in Figure 2B. Each case contributes one experimental value and one saved prediction. See [the offline check](REPRODUCE.md). The [Figure 1 table](../figures/figure_1.csv) lists the reported L20 length and coordinate-token share separately.

## Historical full-benchmark results

The original scoring report (`score_lines_output.txt`) recorded these values for 3,945 variants. The intervals are 95% bootstrap intervals over 125 sequence clusters. This checkout contains the antibody subset only, so it cannot independently verify the full-benchmark statistics. The archived Pearson value (0.537) differs from the value in the revised manuscript (0.541). Resolving that difference requires the full prediction and label tables for the corresponding runs.

| Format | Pearson r | Spearman ρ | MAE (kcal/mol) |
|---|---|---|---|
| L20 | 0.537 [0.491, 0.579] | 0.535 [0.496, 0.574] | 0.97 [0.80, 1.15] |

For paired comparisons below, an asterisk marks a 95% interval excluding zero. There was no correction for multiple comparisons. See [limitations](LIMITATIONS.md).

## Selected comparisons with Flex ddG and StaB-ddG

This section reports selected results from the original study. Sample sizes refer to the original analysis sets. The current antibody case files contain L20 predictions only.

`scripts/baselines/*.py` → the `*_output.txt` files with the same names. Baseline predictions are those shipped in [LDeng0205/StaB-ddG](https://github.com/LDeng0205/StaB-ddG) at commit `b19a5d72637a6b581b16f38af39383658e5ae1a5`.

### Which variants are shared (`overlap_audit_output.txt`)

| File | Contents | Single-point variants | In our 3,945 | Covers our 3,945 |
|---|---|---|---|---|
| StaB-ddG.csv | held-out test clusters only | 944 | 909 (96.3 %) | 23.0 % |
| flexddg.csv | training and test clusters | 2,910 | 2,751 (94.5 %) | 69.7 % |
| Original primary comparison | shared study set | 935 | 900 | |

Flex ddG uses a fixed energy function. StaB-ddG's README states that its final checkpoint is fine-tuned on stability and SKEMPI binding data and that `StaB-ddG.csv` holds test-split predictions.

The 900 common variants come from StaB-ddG's 20 test clusters (81 PDB entries) and are **578 other + 322 TCR–pMHC, 0 antibody–antigen, 0 protease–inhibitor** (all 3,945: 52 % / 23 % / 14 % / 11 %).

### The same 900 variants (`compare_baselines_output.txt`)

| Method | Spearman | Pearson† |
|---|---|---|
| Flex ddG | 0.399 [0.333, 0.459] | 0.396 [0.339, 0.464] |
| StaB-ddG (fine-tuned on SKEMPI) | 0.455 [0.384, 0.521] | 0.441 [0.381, 0.503] |
| **L20** | **0.475 [0.417, 0.532]** | **0.407 [0.353, 0.478]** |

| Paired difference | ΔSpearman | ΔPearson† |
|---|---|---|
| **L20 − Flex ddG** | **+0.077 [+0.025, +0.136] \*** | +0.011 [−0.039, +0.070] |
| L20 − StaB-ddG | +0.021 [−0.054, +0.092] | −0.034 [−0.110, +0.044] |

† One variant (`1OGA_ABC_DE`, `SE95A`, label −0.02) gets a Flex ddG prediction of 139.4 kcal/mol and alone drags Flex's Pearson from 0.396 to 0.122 on these 900. The Pearson columns omit that variant for every method (`pearson_without_outlier_output.txt`, post hoc). The Spearman columns use all 900 variants.

### More variants, fewer baselines

| Set | n (clusters) | L20 | Baseline | ΔSpearman (L20 − baseline) |
|---|---|---|---|---|
| covered by Flex ddG | 2,751 (94) | 0.495 | Flex ddG 0.395 | **+0.100 [+0.055, +0.131] \*** |
| covered by StaB-ddG | 909 (30) | 0.476 | StaB-ddG 0.455 | +0.021 [−0.054, +0.091] |
| Original antibody–antigen comparison | 381 (15) | 0.537 | Flex 0.411 | +0.126 [−0.033, +0.219] |

The within-complex analysis covered 69 complexes with at least 10 variants each (2,263 variants). Mean Spearman correlations were 0.498 [0.451, 0.549] for L20, 0.406 for Flex ddG. The difference between L20 and Flex ddG was +0.092 [+0.036, +0.149].

### Summary

* L20 ranked variants better than Flex ddG on the shared 900 variants and the larger 2,751-variant set. The antibody–antigen comparison with Flex ddG had an interval that included zero.
* On the shared 900 variants, the interval for L20 versus StaB-ddG included zero.
