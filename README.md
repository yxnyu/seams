# SEAMS-SKEMPI: interface-chemistry records for zero-shot ΔΔG prediction

Can a frozen language model predict the effect of a point mutation on protein–protein binding, **without recalling the complex from memory**, if a program has first compiled the interface chemistry into a short text record?

## All 551 antibody–antigen cases

**[View the CSV](cases/SEAMS_antibody_cases.csv) · [Download the Excel workbook](cases/SEAMS_antibody_cases.xlsx)**

Both files contain the same 551 antibody–antigen records from the original SEAMS study. Every row includes an experimental ΔΔG and a SEAMS (L20) prediction in kcal/mol. The group includes 12 records with a second classification, each counted once.

**FoldX coverage.** Filter the CSV by `foldx_status = matched` or the workbook by `已匹配` for all 423 records with a third-party FoldX prediction. The remaining 128 rows have blank FoldX fields. The manuscript reports a separate FoldX set of 548 records in Supplementary Table R2.1. Its original scores are unavailable in this archive.

The [source code](src/) and [scripts](scripts/) are unchanged. The full input tables, self-test fixtures and run outputs are absent from this checkout. The [study documentation](docs/DATA.md) describes the original study. Reproducing its full results requires additional files.

## Original study documentation

* [docs/PROTOCOL.md](docs/PROTOCOL.md): design, masking, observers, testers, pre-registered rules, audits
* [docs/RESULTS.md](docs/RESULTS.md): every result table
* [docs/REPRODUCE.md](docs/REPRODUCE.md): commands, expected output, what is and is not exactly reproducible
* [docs/DATA.md](docs/DATA.md): files, sources, licences, what is deliberately not shipped
* [docs/LIMITATIONS.md](docs/LIMITATIONS.md): read this before citing a number

## Citation and licence

Code: MIT (see `LICENSE`). Third-party data keep their own terms (see `docs/DATA.md`). Citation: *to be added.*
