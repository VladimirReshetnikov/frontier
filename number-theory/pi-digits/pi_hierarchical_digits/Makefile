PYTHON ?= python3
PDFLATEX ?= pdflatex

.PHONY: all pdf checks

all: pdf

pdf:
	$(PDFLATEX) -halt-on-error pi_hierarchical_digits.tex
	$(PDFLATEX) -halt-on-error pi_hierarchical_digits.tex

checks:
	$(PYTHON) check_template_certificate.py
	$(PYTHON) check_pi_blocks.py
	$(PYTHON) check_algebra.py
