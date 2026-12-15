# SEAMS-PPI results

## What can be checked here

The [551 antibody–antigen cases](../cases/SEAMS_antibody_cases.csv) give **Spearman ρ = 0.555** for SEAMS-PPI in Figure 2B. Each case contributes one experimental value and one saved prediction. See [the offline check](REPRODUCE.md). The [Figure 1 table](../figures/figure_1.csv) lists the reported SEAMS-PPI length and coordinate-token share separately.

## Correction to the full-benchmark Pearson correlation

The authors confirm **Pearson r = 0.541** for the primary masked SEAMS-PPI evaluation with Claude Sonnet 5.5 (Figure 2A, Table 1 and Supplementary Table R2.2). This correction supersedes the previous full-benchmark Pearson entry and its confidence interval. The table reports the revised manuscript values. The 3,945 paired measurements and predictions needed to recalculate them are outside this checkout.

| Primary evaluation | Substitutions | Mutation-only r | SEAMS-PPI r | Difference |
|---|---:|---:|---:|---:|
| Claude Sonnet 5.5 | 3,945 | 0.251 | **0.541** | +0.290 |
| GPT-5.6 Sol | 3,945 | 0.203 | 0.430 | +0.227 |

## Ranking in Figure 2B

| Cohort | SEAMS-PPI ρ (n) | FoldX 5.1 ρ (n) |
|---|---:|---:|
| Full benchmark | 0.535 (3,945) | 0.433 (3,913) |
| Antibody–antigen | **0.555 (551)** | 0.291 (548) |

Each method uses all substitutions it scored, as specified in Supplementary Table R2.1. The 551 saved SEAMS-PPI predictions yield a pooled Spearman ρ of 0.5550154121 using average ranks for ties. Only this cell can be recalculated from the case files. No FoldX case-level predictions are distributed here.

The historical scoring summary also reports a full-set Spearman ρ of 0.535 [0.496, 0.574] and MAE of 0.97 [0.80, 1.15] kcal/mol, with 95% bootstrap intervals over 125 sequence clusters. The separate Flex ddG comparison below uses a different subset and metric from the Figure 2A correction.

For paired comparisons below, an asterisk marks a 95% interval excluding zero. There was no correction for multiple comparisons. See [limitations](LIMITATIONS.md).

## Selected comparisons with Flex ddG and StaB-ddG

This section reports selected results from the original study. Sample sizes refer to the original analysis sets. The current antibody case files contain SEAMS-PPI predictions only.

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
| **SEAMS-PPI** | **0.475 [0.417, 0.532]** | **0.407 [0.353, 0.478]** |

| Paired difference | ΔSpearman | ΔPearson† |
|---|---|---|
| **SEAMS-PPI − Flex ddG** | **+0.077 [+0.025, +0.136] \*** | +0.011 [−0.039, +0.070] |
| SEAMS-PPI − StaB-ddG | +0.021 [−0.054, +0.092] | −0.034 [−0.110, +0.044] |

† One variant (`1OGA_ABC_DE`, `SE95A`, label −0.02) gets a Flex ddG prediction of 139.4 kcal/mol and alone drags Flex's Pearson from 0.396 to 0.122 on these 900. The Pearson columns omit that variant for every method (`pearson_without_outlier_output.txt`, post hoc). The Spearman columns use all 900 variants.

### More variants, fewer baselines

| Set | n (clusters) | SEAMS-PPI | Baseline | ΔSpearman (SEAMS-PPI − baseline) |
|---|---|---|---|---|
| covered by Flex ddG | 2,751 (94) | 0.495 | Flex ddG 0.395 | **+0.100 [+0.055, +0.131] \*** |
| covered by StaB-ddG | 909 (30) | 0.476 | StaB-ddG 0.455 | +0.021 [−0.054, +0.091] |
| Antibody–antigen subset shared with Flex ddG (Spearman ρ) | 381 (15) | 0.537 | Flex 0.411 | +0.126 [−0.033, +0.219] |

The within-complex analysis covered 69 complexes with at least 10 variants each (2,263 variants). Mean Spearman correlations were 0.498 [0.451, 0.549] for SEAMS-PPI, 0.406 for Flex ddG. The difference between SEAMS-PPI and Flex ddG was +0.092 [+0.036, +0.149].

### Summary

* SEAMS-PPI ranked variants better than Flex ddG on the shared 900 variants and the larger 2,751-variant set. The antibody–antigen comparison with Flex ddG had an interval that included zero.
* On the shared 900 variants, the interval for SEAMS-PPI versus StaB-ddG included zero.
