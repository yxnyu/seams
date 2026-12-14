# Reproducing the results

Three levels, from cheap and exact to expensive and stochastic.

**Environment.** Python ≥ 3.9, `numpy ≥ 1.26`, `scipy ≥ 1.11` (`requirements.txt`); scikit-learn only for the optional ridge analysis (`requirements-extra.txt`). Tested on macOS (Apple silicon) with
(a) Python 3.12.14, numpy 2.5.4, scipy 1.18.1, and (b) Python 3.9.6, numpy 2.0.2, scipy 1.13.1, scikit-learn 1.6.1. Linux and Windows were not tested; `scripts/fetch_external.sh` needs `bash`, `curl` and `shasum` or `sha256sum`.

## Level A — re-score the stored predictions (exact)

```bash
python -m pip install -r requirements.txt
bash scripts/fetch_external.sh        # 4 public files from LDeng0205/StaB-ddG at a pinned commit, sha256-checked, 2.3 MB -> external/
python scripts/make_labels.py         # ddG labels from SKEMPI; prints "label checksum OK"
make PY=python score                  # about 4 minutes
make PY=python baselines              # about 3 minutes
python scripts/verify.py              # compares results/reproduced/ with results/original/  ->  VERIFY PASS
```

Without `make`, run the lines of the corresponding target in the `Makefile` by hand. Optional: `python -m pip install -r requirements-extra.txt && make PY=python ridge` (about 3 minutes).

**What "match" means.** `verify.py` requires identical text and every number within 1.5 units of its last printed digit. In our runs the three scoring files (`score_blind`, `score_lines`, `score_lines_extra`) were byte-identical to the originals, under both environments above.

| Result | Script | Output file (`results/original/`) | Where described |
|---|---|---|---|
| Round 1: D vs original, 1,000-variant control | `scripts/score_round1.py` | `score_blind_output.txt` | RESULTS §1 |
| Round 2: B, L5, L10, L20, pre-registered contrasts | `scripts/score_arms.py` | `score_lines_output.txt` | RESULTS §2 |
| Round 2 exploratory: averaging, by class, halves of B | `scripts/score_arms_extra.py` | `score_lines_extra_output.txt` | RESULTS §2 |
| Round 1 by class (exploratory) | `scripts/score_round1_by_class.py` | `score_blind_by_class_output.txt` | – |
| Agent-free information check | `scripts/analysis/ridge_lines_curve.py`, `ridge_observer_lines.py` | `ridge_lines_curve_output.txt`, `ridge_observer_lines_output.txt` | RESULTS §2 |
| Structure and coverage of the baseline files | `scripts/baselines/inspect_baselines.py` | `inspect_baselines_output.txt` | RESULTS §3 |
| Sign convention of the baseline files | `scripts/baselines/check_sign.py` | `check_sign_output.txt` | RESULTS §3 |
| Why the common set is small | `scripts/baselines/overlap_audit.py`, `our_exclusions.py` | `overlap_audit_output.txt`, `our_exclusions_output.txt` | RESULTS §3 |
| **Comparison with Flex ddG / FoldX / StaB-ddG** | `scripts/baselines/compare_baselines.py` | `compare_baselines_output.txt` | RESULTS §3 |
| Post hoc diagnostics (Flex outlier, label agreement) | `diagnose_baselines.py`, `pearson_without_outlier.py` | `diagnose_baselines_output.txt`, `pearson_without_outlier_output.txt` | RESULTS §3 |

**Why the labels are regenerated and not shipped.** SKEMPI is a third-party database. `make_labels.py` applies the study's row filter to the SKEMPI table you download and checks the sha256 of the resulting label vector against `data/expected/labels.sha256`, so a pass proves they are the labels used in the study. The two audit scripts that print "largest complexes" lists were made deterministic (sorted iteration) after their first run, and their stored outputs were regenerated once; the numbers did not change, only the order of equal counts.

## Level B — rebuild the cards from the structures

The cards are a deterministic function of the SKEMPI 2.0 PDB files (the folder the StaB-ddG README points to: `https://life.bsc.es/pid/skempi2/database/download/SKEMPI2_PDBs.tgz`, one `<pdb_id>.pdb` per entry).

```bash
python scripts/selftest.py                                   # 3 complexes (215 variants), seconds  ->  SELFTEST PASS
python scripts/build_cards.py --pdb-dir <PDBs> --out build   # all 313 complexes, about 10 minutes (454 s base cards + 173 s observer 2 in the original run)
# a quick subset from the bundled example PDBs (about 45 s):
python scripts/build_cards.py --pdb-dir examples/selftest/pdb --out build_example \
    --complex 1CHO_EFG_I --complex 1KNE_A_P --complex 3EQY_A_C
```

`build_cards.py` runs the whole chain (anonymised structures → base cards → observer 1 → L10 and L5 → observer 2 → L20) and compares every card with the shipped one. Expected last line: `BUILD CHECK PASS`.

**What is exact and what is not.** The base cards are byte-identical to the shipped ones. The observer lines are identical except for one tie-sensitive part: the list of H-bond partner atoms at the end of the "best mutant rotamer" line. The observer-1 module iterates over string-keyed containers, so the order of equally close partners, and the three shown when more qualify, change with `PYTHONHASHSEED` and with the numpy / scipy build. The script fixes `PYTHONHASHSEED=0` so that a rebuild is repeatable; the study's own seed was not recorded, so the shipped cards cannot be regenerated bit for bit. In the checked example 189 of 215 cards were byte-identical and 26 differed only in that list. The shipped cards are the ones the testers read; all scores use them.

**What was checked, in this repository layout.**

| Check | Variants | Base cards | L5 / L10 / L20 cards |
|---|---|---|---|
| `selftest.py`, 3 example complexes | 215 | 215 byte-identical | – |
| `build_cards.py` on the same 3 complexes | 215 | 215 byte-identical | 189 byte-identical, 26 differ only in the tied partner list, 0 elsewhere |
| `build_cards.py` on 12 random complexes (`random.Random(0).sample` of the sorted complex ids: 3D5S_A_C, 3N06_A_B, 1CT0_E_I, 2BTF_A_P, 4HFK_A_BD, 3VR6_ABCDEF_GH, 3KUD_A_B, 2NU2_E_I, 3SZK_AB_C, 3BT1_A_U, 4YFD_A_B, 1Y3C_E_I) | 293 | 293 byte-identical | 287 byte-identical, 6 differ only in the tied partner list, 0 elsewhere |

The package this builder came from had also been checked on a different 12-complex subset (605 base cards identical). The full 313-complex rebuild was **not** re-run in this layout.

## Level C — re-run the testers (stochastic, costs tokens)

The task files the testers read are regenerated exactly: `python scripts/tester/check_tasks.py` rebuilds the 160 files from the shipped cards and compares their sha256 with the originals (`TASK CHECK PASS`).

To re-run an arm you need Claude Code with sub-agents:

1. `SEAMS_RUN_DIR=runs/exp python scripts/tester/make_tasks.py L20 data/cards/cards_L20.json.gz data/ids_all_3945.json 100 L20seed` (seeds per arm are in `docs/PROTOCOL.md`).
2. Launch one `Explore` sub-agent per batch with the prompt given in `docs/PROTOCOL.md`, at most 20 at a time. Each agent reads only its task file and pipes its numbers into `runs/exp/submit.py`.
3. `python scripts/tester/merge_predictions.py --preds-dir runs/exp/preds --prefix L20 --out my_L20.tsv`, then score it by placing the file as `data/predictions/L20.tsv` (keep a backup of the original).

Cost of the study's runs (output tokens, de-duplicated by API message id; the app's per-agent token figures are a different measure): round 1, D arm 40 agents ≈ 2.91 M and the 1,000-variant control 10 agents ≈ 0.61 M; round 2, 111 agents (B2, L5, L20 and observer 2) ≈ 7.16 M output, ≈ 26.4 M cache-write and ≈ 78.7 M cache-read tokens. Expect different numbers on a re-run: the same prompt run twice gave per-card predictions that correlate 0.91–0.93, and the tester's model or default effort may have changed since.
