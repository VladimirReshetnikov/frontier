PYTHON ?= python3

.PHONY: all checks figures pdf clean

all: checks figures pdf

checks:
	$(PYTHON) code/verify_exhaustive.py --output data/verification_results.json
	$(PYTHON) code/verify_approximate.py --output data/approximate_results.json
	$(PYTHON) code/verify_renyi.py --output data/renyi_verification_results.json
	$(PYTHON) code/verify_discrete.py --output data/discrete_results.json
	$(PYTHON) code/certify_table.py --output data/table_certificate.json

figures:
	$(PYTHON) code/make_figures.py

pdf:
	latexmk -pdf -interaction=nonstopmode -halt-on-error union_closed_refinements.tex

clean:
	latexmk -c union_closed_refinements.tex
