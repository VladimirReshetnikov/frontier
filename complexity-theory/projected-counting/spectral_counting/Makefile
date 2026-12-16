PYTHON ?= python3
PDFLATEX ?= pdflatex

.PHONY: all pdf check demo clean

all: pdf check

pdf:
	$(PDFLATEX) -interaction=nonstopmode -halt-on-error spectral_counting.tex
	$(PDFLATEX) -interaction=nonstopmode -halt-on-error spectral_counting.tex
	$(PDFLATEX) -interaction=nonstopmode -halt-on-error spectral_counting.tex

check:
	$(PYTHON) run_checks.py --output checks.txt

demo:
	$(PYTHON) demo.py

clean:
	rm -f spectral_counting.aux spectral_counting.log spectral_counting.out spectral_counting.toc
