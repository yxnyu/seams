# Figure data for SEAMS v1

These four CSV files contain 110 numerical results checked against the main text, captions or Table 1 of the [v1 manuscript](https://doi.org/10.64898/2026.12.07.772006). Each row is a statistic. Figure 2 has a separate [551-row antibody table](../cases/SEAMS_antibody_cases.csv) and [workbook](../cases/SEAMS_antibody_cases.xlsx).

| File | Rows | What to look for |
|---|---:|---|
| [Figure 1](figure_1.csv) | 8 | Means over three calls, a reference measurement, four mean token counts and an endpoint visit count |
| [Figure 3](figure_3.csv) | 20 | Errors and correlations for 34 cycles, nine clusters and 77 comparisons |
| [Figure 4](figure_4.csv) | 28 | Two-arm, three-arm and pairwise comparisons with different denominators |
| [Figure 5](figure_5.csv) | 54 | Query and resource use, ranking quality, decision time, occupancy and coverage |

## How to read a row

| Column | Meaning |
|---|---|
| `panel`, `paper_location` | Figure or panel and the place where the value appears. The label `3` covers the coupling analysis in the Figure 3 results. |
| `metric`, `group` | Quantity and comparison group. MAE means mean absolute error. |
| `n`, `sample_unit` | Count and its unit for this row. A session, a pair and a record have different denominators. |
| `paper_value` | Value at the precision used in the paper. |
| `archive_value` | Value calculated or transcribed from archived materials, displayed to at most nine decimal places. |
| `unit` | Unit of the value. Percentages use a 0–100 scale. |
| `source_id` | Key into [sources.csv](sources.csv). A plus sign joins multiple sources. |
| `basis` | How the archive value was obtained, as defined below. |

All 110 values round to the published numbers at the paper's displayed precision. This check covers the selected results. It does not establish that every experiment can be rerun from this repository.

- **Recomputed** (70) uses arithmetic on archived records or counts. No model calls or simulations were repeated.
- **Source table** (36) uses values from existing data tables, with unit conversion where needed.
- **Reported summary** (4) identifies the four mean token counts in Figure 1B. The archive supplies the means without a complete set of individual counts.

## Comparison notes

**Figure 1.** The two predictions in panel A each average three calls for the same example. The observed value appears once. Panel B gives four aggregate lengths across 3,945 records. Panel C reports a count from the example also discussed in Figure 5F.

**Figure 3.** The rank calculation uses the original decimal responses. For the 34 records with three responses each, ranking their exact sums preserves the ties in their means. The resulting control Spearman correlation rounds to 0.336. Using the previously exported floating-point means can break ties. The total-error comparison and coupling-error comparison measure different outcomes.

**Figure 4.** Panels B and C use 2,150 records from 392 enzymes. Panel D uses 2,144 shared records from 391 enzymes and gives both weighting schemes. Panel E uses 854 distinguishable pairs from 136 enzymes. Predicted ties count separately from correct orderings.

**Figure 5.** Panel A uses the numerical-facts control for the single-variant comparison. The 117 paired cases and the 534 control calls have different scopes. Batch latency averages the 10 valid paired sessions within each of four complexes, then weights complexes equally. Panel B uses submitted list order and weights all five pools equally. The cost estimate for 80-candidate lists uses the study rates in Supplementary Table R5.4 and counts all attempts per valid list. Panels C and D report five pairs per interface and one pair per system, respectively. Panel E reports individual pairs and their means. Panel F uses one final observation per trajectory.

## Provenance and scope

[The source index](sources.csv) records 21 archive members, their row counts excluding headers, and SHA-256 digests of the original file bytes. Paths are relative to `SEAMS_772006v1_Data/`. For B4, the part after `!` identifies a member inside a second ZIP. Its digest and row count refer to the inner CSV.

Archive name `SEAMS_772006v1_Data.zip`  
Archive SHA-256 `9435b3afac0e1b8110fdea05f9992df697776766b1af0f8b38d5f9eaa5362513`

The source index is a record of provenance. This directory contains no individual model replies, structures, raw trajectories or unverified estimates. The [original study documentation](../docs/DATA.md) describes additional material used in the full study. Third-party source materials retain their original terms.
