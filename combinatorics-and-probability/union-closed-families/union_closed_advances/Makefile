.PHONY: all pdf checks clean

all: checks pdf

pdf:
	latexmk -pdf -interaction=nonstopmode -halt-on-error union_closed_advances.tex

checks:
	python3 code/run_checks.py

clean:
	latexmk -c union_closed_advances.tex
