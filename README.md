# SEAMS-SKEMPI: interface-chemistry records for zero-shot ΔΔG prediction

Can a frozen language model predict the effect of a point mutation on protein–protein binding, **without recalling the complex from memory**, if a program has first compiled the interface chemistry into a short text record?

## L20 and FoldX on 200 antibody–antigen cases

**[View the CSV](cases/SEAMS_200_cases.csv) · [Download the Excel workbook](cases/SEAMS_200_cases.xlsx)**

Both files contain the same 200 cases. Each row has two matching IDs, an experimental ΔΔG, a SEAMS (L20) prediction, the original and sign-adjusted third-party FoldX scores, and the two absolute errors. All measurements and errors are in kcal/mol.

Every row belongs to the **AB/AG** group. Of the antibody–antigen records, 423 had an experimental value and both predictions. We sorted the SHA-256 hashes of their UTF-8 `S_id` strings in ascending order and took the first 200 distinct IDs. Selection was independent of scores and errors.

The [source code](src/) and [scripts](scripts/) are unchanged. The full input tables, self-test fixtures and run outputs are absent from this checkout. The [study documentation](docs/DATA.md) describes the original study. Reproducing its full results requires additional files.

## Original study documentation

* [docs/PROTOCOL.md](docs/PROTOCOL.md): design, masking, observers, testers, pre-registered rules, audits
* [docs/RESULTS.md](docs/RESULTS.md): every result table
* [docs/REPRODUCE.md](docs/REPRODUCE.md): commands, expected output, what is and is not exactly reproducible
* [docs/DATA.md](docs/DATA.md): files, sources, licences, what is deliberately not shipped
* [docs/LIMITATIONS.md](docs/LIMITATIONS.md): read this before citing a number

## Citation and licence

Code: MIT (see `LICENSE`). Third-party data keep their own terms (see `docs/DATA.md`). Citation: *to be added.*
