# SEAMS

[SEAMS L20](#seams-l20) · [Codex skill](#codex-skill) · [Study overview](figures/README.md) · [Source index](figures/sources.csv) · [Antibody cases](cases/SEAMS_antibody_cases.csv)

## SEAMS L20

SEAMS represents a molecular interface as a compact chemical record. In the masked single-substitution benchmark, **L20** is the text supplied to the language model alongside the task instructions. It describes the interface, the local environment, the change in side-chain properties and the contacts with each partner. A mapping back to the reference coordinates supports auditing.

**Figure 1B** reports an estimated mean of **748 tokens** per L20 record across **3,945 substitutions**, equivalent to **0.45%** of the token count for the interacting chains’ PDB ATOM records. This estimate covers the record alone. The [protocol](docs/PROTOCOL.md) explains how it is assembled and the [reproduction guide](docs/REPRODUCE.md) shows how to check an example.

## Codex skill

The `$seams` skill reads archived records and checks the Figure 2B antibody result offline. It uses Python 3.9 or later and the standard library. The scripts make no model calls and do not generate predictions for new structures.

### Install and try it

1. Open [seams.zip](skills/seams.zip), select **Download raw file** and extract it. If you already have this repository, use [skills/seams/](skills/seams/) directly.
2. Copy the entire `seams` folder into `~/.codex/skills/` (or `$CODEX_HOME/skills/` if configured). Check that `seams/SKILL.md` sits directly inside the skills directory. Keep `agents/`, `assets/`, `references/` and `scripts/` together.
3. Open a new Codex conversation and enter `$seams 复现图 2B 的抗体组结果`. Expect **551 cases** and **Spearman ρ = 0.555** using the saved L20 predictions.

| Example prompt | What you get |
|---|---|
| `$seams 导出随包示例 S00004 的 L20 文本` | One verified text record. `E0826` is the same case. |
| `$seams 展示酶示例 2` | The second of three archived SbCAD4 cards from Figure 1C. Choose 1, 2 or 3. |
| `$seams 展示 DNA` | Summaries for 1DNH (Figure 1B) and 1YTB (Figure 5D). |
| `$seams 展示 RNA 8D28` | A summary of 8D28 from Figures 1B and 5D. |

The bundle includes all 551 rows for scoring and **one** complete L20 text example. Reconstructing the other texts requires the original local `seams-skempi` project. The DNA and RNA views summarize archived tables. See the [record sources](skills/seams/references/records.md) and [Figure 2B methods](skills/seams/references/figure2b.md) for details.

### Run without Codex

From the repository root, run any of these commands. The first checks the repository CSV against the bundled snapshot. The remaining commands print records to the terminal.

```sh
python3 -I skills/seams/scripts/reproduce.py --cases cases/SEAMS_antibody_cases.csv --json
python3 -I skills/seams/scripts/l20.py --demo
python3 -I skills/seams/scripts/records.py enzyme-2
python3 -I skills/seams/scripts/records.py DNA
python3 -I skills/seams/scripts/records.py 8D28
```

For more options, including local archive checks, see [SKILL.md](skills/seams/SKILL.md).

## Data by figure

These tables report selected results from [SEAMS, preprint v1](https://doi.org/10.64898/2026.12.07.772006), with Figure 1B updated to match the revised L20 presentation. Figure 2 contains individual antibody cases. Counts in the summary files refer to reported statistics, so they should not be added to the number of cases.

| Figure | Coverage | File |
|---|---|---|
| 1 | Masked example, L20 length and share of coordinate tokens, and endpoint summary | [6 values](figures/figure_1.csv) |
| 2 | All 551 antibody–antigen records with measured and L20 values | [CSV](cases/SEAMS_antibody_cases.csv) · [Excel](cases/SEAMS_antibody_cases.xlsx) |
| 3 | Error, agreement and ordering across 34 cycles | [20 values](figures/figure_3.csv) |
| 4 | Two-arm and three-arm results, effect classes and ordering | [28 values](figures/figure_4.csv) |
| 5 | Query use, ranking, timing, recovery and simulation summaries | [54 values](figures/figure_5.csv) |

[Reading the tables](figures/README.md) explains the denominators, precision and source of each value. The four summary files contain 70 values recalculated from archived records, 36 taken from source tables, one reported mean and one manuscript estimate. The last row type has no independent archive value.

## Figure 2 antibody data

Both files contain the same 551 antibody–antigen records from the original SEAMS study. Every row includes an experimental ΔΔG and a SEAMS (L20) prediction in kcal/mol. The group includes 12 records with a second classification, each counted once.

The CSV and workbook include the study ID, collaborator ID, experimental value, L20 prediction, absolute error and group. All six fields are complete for every case.

The [source code](src/) and [scripts](scripts/) are included. The full input tables, self-test fixtures and run outputs are outside the scope of this checkout. The [study documentation](docs/DATA.md) describes the original study. Reproducing its full results requires additional files.

## L20 documentation

* [docs/PROTOCOL.md](docs/PROTOCOL.md): record construction, masking and evaluation
* [docs/RESULTS.md](docs/RESULTS.md): selected results from the original study
* [docs/REPRODUCE.md](docs/REPRODUCE.md): offline checks and requirements for the full study
* [docs/DATA.md](docs/DATA.md): files, sources, licences, what is deliberately not shipped
* [docs/LIMITATIONS.md](docs/LIMITATIONS.md): read this before citing a number

## Citation and licence

Code: MIT (see `LICENSE`). Third-party data keep their own terms (see `docs/DATA.md`). Citation: *to be added.*
