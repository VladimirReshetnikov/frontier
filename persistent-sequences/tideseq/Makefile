PYTHON ?= python3
export PYTHONPATH := src
export PYTHONDONTWRITEBYTECODE := 1
export SJ_BASELINES ?= external
OUT ?= rerun
.PHONY: check demo summary paper fetch upstream compare

check: demo
	mkdir -p "$(OUT)"
	$(PYTHON) tests/check.py > "$(OUT)/check.json"
	diff -u results/check.json "$(OUT)/check.json"
	$(PYTHON) tests/clock.py > "$(OUT)/clock.csv"
	diff -u results/clock.csv "$(OUT)/clock.csv"
	$(PYTHON) tests/report.py results > "$(OUT)/archived_report.txt"
	diff -u results/report.txt "$(OUT)/archived_report.txt"

demo:
	$(PYTHON) demo.py

summary:
	$(PYTHON) tests/report.py results

paper:
	tectonic tideseq.tex

fetch:
	$(PYTHON) tests/get_baselines.py "$(SJ_BASELINES)"

upstream:
	mkdir -p "$(OUT)"
	$(PYTHON) tests/upstream.py > "$(OUT)/upstream.txt"
	diff -u results/upstream.txt "$(OUT)/upstream.txt"

compare: upstream
	$(PYTHON) tests/paired.py > "$(OUT)/paired.csv"
	$(PYTHON) tests/assembly.py > "$(OUT)/assembly.csv"
	$(PYTHON) tests/reads.py > "$(OUT)/reads.csv"
	$(PYTHON) tests/report.py "$(OUT)" > "$(OUT)/report.txt"
	cat "$(OUT)/report.txt"
