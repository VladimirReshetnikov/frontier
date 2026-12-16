.PHONY: all pdf checks clean

all: checks pdf

pdf:
	latexmk -pdf -interaction=nonstopmode -halt-on-error paper.tex

checks:
	python3 code/check_local.py
	python3 code/check_lll.py
	python3 code/check_gaussian.py
	python3 code/certify_results.py

clean:
	latexmk -c paper.tex

