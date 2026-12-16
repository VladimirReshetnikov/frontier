PYTHON ?= python3
PDFLATEX ?= pdflatex

.PHONY: all pdf check clean

all: pdf check

pdf: split_polar_counts.tex
	$(PDFLATEX) -interaction=nonstopmode -halt-on-error split_polar_counts.tex
	$(PDFLATEX) -interaction=nonstopmode -halt-on-error split_polar_counts.tex

check:
	$(PYTHON) -B verify.py | tee checks.txt

clean:
	rm -f *.aux *.log *.out preview_page*.png
	rm -rf __pycache__
