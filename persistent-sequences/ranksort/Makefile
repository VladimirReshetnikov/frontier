PYTHON ?= python3
export PYTHONPATH := src
export PYTHONDONTWRITEBYTECODE := 1

.PHONY: test example work bench paper all
all: test example work paper
test:
	$(PYTHON) tests/verify.py > results/validation.new
	diff -u results/validation.json results/validation.new
	$(PYTHON) tests/light_check.py > results/light.new
	diff -u results/light.json results/light.new
	rm results/validation.new results/light.new
example:
	$(PYTHON) example.py
work:
	$(PYTHON) tests/work.py > results/work.new
	diff -u results/work.csv results/work.new
	rm results/work.new
bench:
	$(PYTHON) tests/bench.py
paper:
	tectonic ranksort.tex
