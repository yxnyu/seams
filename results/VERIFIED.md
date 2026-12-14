# Verification record

What was run, on which environment, and what came out. Date: 2026-12-14, macOS on Apple silicon.

| Environment | Python | numpy | scipy | scikit-learn |
|---|---|---|---|---|
| A | 3.12.14 | 2.5.4 | 1.18.1 | – |
| B | 3.9.6 | 2.0.2 | 1.13.1 | 1.6.1 |

## Level A, from a clean copy (environment B)

A copy of the repository containing only the files tracked by git (no `external/`, no `results/reproduced/`) was made in a new folder and run end to end:

`fetch_external.sh` (4 files, sha256 ok) → `make_labels.py` (**label checksum OK**) → `make score` → `make baselines` → `verify.py` (10 files match) → `make ridge` → `verify.py` (**12 files match, VERIFY PASS**) → `check_tasks.py` (**160 of 160 batches and 160 of 160 task files identical**) → `selftest.py` (**215 of 215 cards, 3 of 3 structures identical**).

## Level A, working copy (environment A)

* `score_round1.py`, `score_arms.py`, `score_arms_extra.py`: outputs **byte-identical** to `results/original/`.
* The baseline scripts matched except two lines that listed equally large complexes in a different order; both scripts were then made deterministic (sorted iteration) and their stored outputs regenerated once. Their output is now the same under different `PYTHONHASHSEED` values and in both environments.
* `score_round1_by_class.py` matches in A and B.

## Level B (environment A)

`build_cards.py`: 3 example complexes (215 variants) and 12 random complexes from the full PDB folder (293 variants): all base cards byte-identical; observer-line cards byte-identical except for the tie-sensitive H-bond partner list in the "best mutant rotamer" line (26 of 215 and 6 of 293 cards); no difference anywhere else. Details in `docs/REPRODUCE.md`.

## Not verified

* A full rebuild of all 313 complexes in this repository layout.
* Linux and Windows.
* Level C (re-running the tester agents), which is stochastic by nature.
