# Convenience targets. Every target is a plain command that you can also type by hand (see docs/REPRODUCE.md).
# Use another interpreter with:  make PY=/path/to/python score
PY  ?= python3
OUT := results/reproduced

.PHONY: help fetch labels score baselines ridge verify selftest tasks reproduce clean

help:
	@echo "make fetch      download the 4 public files used for labels and baselines (pinned commit, sha256-checked)"
	@echo "make labels     derive the ddG labels from SKEMPI and check their sha256"
	@echo "make score      re-score the stored predictions (round 1, round 2, exploratory)"
	@echo "make baselines  the comparison with Flex ddG / FoldX / StaB-ddG and its audits"
	@echo "make ridge      optional agent-free information check (needs scikit-learn)"
	@echo "make verify     compare everything reproduced with the outputs of the original runs"
	@echo "make selftest   rebuild 3 example complexes with the card builder and compare byte for byte"
	@echo "make tasks      regenerate the 160 tester task files and compare them with the ones the testers read"
	@echo "make reproduce  fetch + labels + score + baselines + verify"

fetch:
	bash scripts/fetch_external.sh

labels:
	$(PY) scripts/make_labels.py

$(OUT):
	mkdir -p $(OUT)

score: | $(OUT)
	$(PY) scripts/score_round1.py        > $(OUT)/score_blind_output.txt 2>&1
	$(PY) scripts/score_round1_by_class.py > $(OUT)/score_blind_by_class_output.txt 2>&1
	$(PY) scripts/score_arms.py          > $(OUT)/score_lines_output.txt 2>&1
	$(PY) scripts/score_arms_extra.py    > $(OUT)/score_lines_extra_output.txt 2>&1
	@echo "wrote $(OUT)/score_*_output.txt"

baselines: | $(OUT)
	$(PY) scripts/baselines/inspect_baselines.py        > $(OUT)/inspect_baselines_output.txt 2>&1
	$(PY) scripts/baselines/check_sign.py               > $(OUT)/check_sign_output.txt 2>&1
	$(PY) scripts/baselines/overlap_audit.py            > $(OUT)/overlap_audit_output.txt 2>&1
	$(PY) scripts/baselines/our_exclusions.py           > $(OUT)/our_exclusions_output.txt 2>&1
	$(PY) scripts/baselines/compare_baselines.py        > $(OUT)/compare_baselines_output.txt 2>&1
	$(PY) scripts/baselines/diagnose_baselines.py       > $(OUT)/diagnose_baselines_output.txt 2>&1
	$(PY) scripts/baselines/pearson_without_outlier.py  > $(OUT)/pearson_without_outlier_output.txt 2>&1
	@echo "wrote the baseline outputs to $(OUT)/"

ridge: | $(OUT)
	$(PY) scripts/analysis/ridge_observer_lines.py > $(OUT)/ridge_observer_lines_output.txt 2>&1
	$(PY) scripts/analysis/ridge_lines_curve.py    > $(OUT)/ridge_lines_curve_output.txt 2>&1

verify:
	$(PY) scripts/verify.py

selftest:
	$(PY) scripts/selftest.py

tasks:
	$(PY) scripts/tester/check_tasks.py

reproduce: fetch labels score baselines verify

clean:
	rm -rf $(OUT)/*.txt
