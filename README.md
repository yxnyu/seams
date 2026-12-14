# SEAMS

[Study overview](figures/README.md) · [Source index](figures/sources.csv) · [Antibody cases](cases/SEAMS_antibody_cases.csv)

## Data by figure

These tables accompany [SEAMS, preprint v1](https://doi.org/10.64898/2026.12.07.772006). Figures 1, 3, 4 and 5 contain selected summary values checked against the manuscript. Figure 2 contains individual antibody cases. Counts in the summary files refer to reported statistics, so they should not be added to the number of cases.

| Figure | Coverage | File |
|---|---|---|
| 1 | Masked example, record lengths and endpoint summary | [8 values](figures/figure_1.csv) |
| 2 | All 551 antibody–antigen records with measured and L20 values | [CSV](cases/SEAMS_antibody_cases.csv) · [Excel](cases/SEAMS_antibody_cases.xlsx) |
| 3 | Error, agreement and ordering across 34 cycles | [20 values](figures/figure_3.csv) |
| 4 | Two-arm and three-arm results, effect classes and ordering | [28 values](figures/figure_4.csv) |
| 5 | Query use, ranking, timing, recovery and simulation summaries | [54 values](figures/figure_5.csv) |

[Reading the tables](figures/README.md) explains the denominators, precision and source of each value. The four summary files contain 70 values recalculated from archived records, 36 taken from source tables and four available only as reported means.

## Figure 2 antibody data

Both files contain the same 551 antibody–antigen records from the original SEAMS study. Every row includes an experimental ΔΔG and a SEAMS (L20) prediction in kcal/mol. The group includes 12 records with a second classification, each counted once.

The CSV and workbook include the study ID, collaborator ID, experimental value, L20 prediction, absolute error and group. All six fields are complete for every case.

The [source code](src/) and [scripts](scripts/) are unchanged. The full input tables, self-test fixtures and run outputs are outside the scope of this checkout. The [study documentation](docs/DATA.md) describes the original study. Reproducing its full results requires additional files.

## Original study documentation

* [docs/PROTOCOL.md](docs/PROTOCOL.md): design, masking, observers, testers, pre-registered rules, audits
* [docs/RESULTS.md](docs/RESULTS.md): selected results from the original study
* [docs/REPRODUCE.md](docs/REPRODUCE.md): commands, expected output, what is and is not exactly reproducible
* [docs/DATA.md](docs/DATA.md): files, sources, licences, what is deliberately not shipped
* [docs/LIMITATIONS.md](docs/LIMITATIONS.md): read this before citing a number

## Citation and licence

Code: MIT (see `LICENSE`). Third-party data keep their own terms (see `docs/DATA.md`). Citation: *to be added.*
