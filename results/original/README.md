# results/original

Text outputs of the study's runs. `scripts/verify.py` compares them with what `make score baselines` (and `make ridge`) write to `results/reproduced/`.

| File | Produced by | Notes |
|---|---|---|
| `score_blind_output.txt` | `scripts/score_round1.py` | round 1 (original run vs blind-design card) |
| `score_blind_by_class_output.txt` | `scripts/score_round1_by_class.py` | the study did not store this output; it was produced once, in this repository, and its numbers equal the by-class table that was recorded in the round-1 notes |
| `score_lines_output.txt`, `score_lines_extra_output.txt` | `scripts/score_arms.py`, `scripts/score_arms_extra.py` | round 2, pre-registered and exploratory |
| `ridge_observer_lines_output.txt`, `ridge_lines_curve_output.txt` | `scripts/analysis/ridge_*.py` | agent-free information check; lines starting `[ 12s]` are timings and are ignored by `verify.py` |
| `inspect_baselines_output.txt`, `check_sign_output.txt`, `compare_baselines_output.txt`, `diagnose_baselines_output.txt`, `pearson_without_outlier_output.txt` | `scripts/baselines/*.py` | comparison with Flex ddG / FoldX / StaB-ddG; `compare_baselines_output.txt` first line differs in the path it prints and is ignored |
| `overlap_audit_output.txt`, `our_exclusions_output.txt` | `scripts/baselines/overlap_audit.py`, `our_exclusions.py` | these two were regenerated once after their tie order was made deterministic; the numbers are unchanged |
| `build_logs/` | `scripts/build_cards.py` precursors | `build.log` (base cards), `apply_extras2.log` (observer 2) from the original full run |
