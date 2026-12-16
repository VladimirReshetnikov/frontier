PYTHON ?= python3

.PHONY: all check figures clean
all: paper.pdf

paper.pdf: paper.tex references.tex $(wildcard sections/*.tex) figures/crossover.pdf figures/simulation.pdf
	mkdir -p build
	latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build paper.tex
	cp build/paper.pdf paper.pdf

check:
	$(PYTHON) code/verify_local.py
	$(PYTHON) code/verify_boolean.py
	$(PYTHON) code/verify_binary_polynomials.py
	$(PYTHON) code/symbolic_checks.py
	$(PYTHON) code/numerical_checks.py --skip-simulation

figures:
	$(PYTHON) code/numerical_checks.py

clean:
	rm -rf build
