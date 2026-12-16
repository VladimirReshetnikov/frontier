PYTHON ?= python3
export PYTHONPATH := src
export PYTHONDONTWRITEBYTECODE := 1
export SJ_BASELINES ?= external
OUT ?= rerun

.PHONY: check demo paper fetch compare verify-upstream summary

check: demo
	mkdir -p "$(OUT)"
	$(PYTHON) tests/verify.py > "$(OUT)/validation.json"
	diff -u results/validation.json "$(OUT)/validation.json"
	$(PYTHON) tests/deep_check.py > "$(OUT)/deep.json"
	diff -u results/deep.json "$(OUT)/deep.json"
	$(PYTHON) tests/ladder_check.py > "$(OUT)/ladder.json"
	diff -u results/ladder.json "$(OUT)/ladder.json"
	$(PYTHON) tests/retention.py > "$(OUT)/retention.csv"
	$(PYTHON) tests/summary.py results

demo:
	$(PYTHON) demo.py

summary:
	$(PYTHON) tests/summary.py results

paper:
	tectonic slicejoin.tex

fetch:
	$(PYTHON) tests/get_baselines.py "$(SJ_BASELINES)"

verify-upstream:
	mkdir -p "$(OUT)"
	$(PYTHON) tests/repository_check.py > "$(OUT)/upstream.txt"
	diff -u results/upstream.txt "$(OUT)/upstream.txt"
	$(PYTHON) tests/repository_check.py --counters > "$(OUT)/work.csv"
	diff -u results/work.csv "$(OUT)/work.csv"

compare: verify-upstream
	$(PYTHON) tests/cross_scale.py > "$(OUT)/cross_scale.csv"
	$(PYTHON) tests/compare.py > "$(OUT)/compare.csv"
	$(PYTHON) tests/history.py > "$(OUT)/history.csv"
	$(PYTHON) tests/companion.py > "$(OUT)/companion.csv"
	$(PYTHON) tests/deep_times.py > "$(OUT)/deep_times.csv"
	$(PYTHON) tests/repeat.py > "$(OUT)/repeat.csv"
	$(PYTHON) tests/summary.py "$(OUT)"
