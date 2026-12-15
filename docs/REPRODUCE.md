# Checking SEAMS-PPI

Run these commands from the repository root with Python 3.9 or later. The offline checks use only the standard library. They require no model credentials or network access.

## 1. Read one complete SEAMS-PPI record

```sh
python3 -I skills/seams/scripts/seams_ppi.py --demo
```

The included example is `S00004`, also labelled `E0826`. The script verifies the three saved fragments, joins them in the original order and checks the UTF-8 bytes against the archived SHA-256 digest. To save the exact text, add `--out S00004_seams_ppi.txt` and choose a new filename. The [protocol](PROTOCOL.md) explains the information in the record.

## 2. Recalculate the antibody result in Figure 2B

```sh
python3 -I skills/seams/scripts/reproduce.py --cases cases/SEAMS_antibody_cases.csv --json
```

Expected result **551 cases, pooled Spearman ρ = 0.555** to three decimal places. The check compares the case table with the snapshot distributed in the skill. It ranks the experimental and predicted columns separately, assigns average ranks to ties and correlates those ranks. It uses the saved predictions without making model calls.

## 3. Check the scope of Figure 1B

[Figure 1](../figures/figure_1.csv) gives the estimated average SEAMS-PPI length (748 tokens) and the share of coordinate tokens (0.45%) for the 3,945-substitution benchmark. The 551 antibody predictions and the single example have different denominators. Neither can reproduce the full-benchmark length comparison. See the [source notes](../figures/README.md).

## 4. Checks requiring the original study files

With a complete original project, the reader can verify the digests of the 551 antibody records without exporting them.

```sh
python3 -I skills/seams/scripts/seams_ppi.py --verify-all --project /path/to/seams-skempi
```

This requires the archived record bodies and both lists of annotations. The [data inventory](DATA.md) describes the missing inputs. The skill stores one complete example, the 551 checksums and the saved antibody predictions. Checksums alone cannot recover the other texts.

Rebuilding from structures is a separate operation. The source in [src](../src/) and [study scripts](../scripts/) requires additional files from the original study, including the sample list, identifier mapping, structures and reference outputs. A fresh build can change the order of tied partners on one line. In a historical check on 215 cases, 189 matched byte for byte and 26 differed only in that list. The frozen records were used for scoring. See the [limitations](LIMITATIONS.md).

The full scoring and baseline analyses also require the original prediction, label and cluster tables. The results in [RESULTS.md](RESULTS.md) distinguish those historical analyses from the antibody check above. When comparing reports, use the same scope and output format.

### Scope of the research scripts

The default record format is SEAMS-PPI. The builder keeps the shared record body and annotation fragments needed for auditing. The batch check selects the 40 SEAMS-PPI batches from the original manifest. The scoring scripts read `data/predictions/seams_ppi.tsv` and do not require comparison predictions by default. Use `--compare NAME` with a scoring script to include an extra table in the same format. Such comparisons are exploratory. The optional `--ablate` analysis examines feature blocks in the frozen text.

The report layout has changed. `make verify` requires matching SEAMS-PPI reference reports in `results/original/`. Historical reports covering a different set of comparisons will fail this line-by-line check. This repository does not include those files.
