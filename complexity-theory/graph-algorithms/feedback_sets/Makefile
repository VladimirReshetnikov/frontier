PYTHON ?= python3
DOC = feedback_sets

.PHONY: check paper pdflatex
check:
	@set -e; tmp=$$(mktemp); trap 'rm -f "$$tmp"' EXIT; \
	$(PYTHON) -B verify.py > "$$tmp"; diff -u checks.txt "$$tmp"; \
	test "$$($(PYTHON) -B count.py junctions.json --check)" = "[0, 0, 4, 49, 211, 494]"; \
	test "$$($(PYTHON) -B count.py junctions.json --independent --check)" = "[0, 0, 4, 14, 16, 13]"; \
	test "$$($(PYTHON) -B count.py signed.json --check)" = "[0, 0, 12, 52, 26]"; \
	echo "Transcript and examples agree."

paper:
	tectonic $(DOC).tex

pdflatex:
	pdflatex -halt-on-error -interaction=nonstopmode $(DOC).tex
	pdflatex -halt-on-error -interaction=nonstopmode $(DOC).tex
	pdflatex -halt-on-error -interaction=nonstopmode $(DOC).tex

