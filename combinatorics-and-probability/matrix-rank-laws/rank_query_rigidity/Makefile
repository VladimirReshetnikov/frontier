PYTHON ?= python3

.PHONY: all verify figures clean
all: verify figures paper.pdf

verify:
	$(PYTHON) code/verify_moments.py > data/moment_checks.json
	$(PYTHON) code/verify_f16.py > data/f16_checks.json

figures: verify
	$(PYTHON) code/make_figures.py

paper.pdf: paper.tex figures/diameter.pdf figures/f16_distributions.pdf
	latexmk -pdf -interaction=nonstopmode -halt-on-error paper.tex

clean:
	latexmk -c paper.tex
