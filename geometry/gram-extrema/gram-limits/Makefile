.PHONY: checks clean

paper.pdf: paper.tex
	latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build paper.tex
	cp build/paper.pdf paper.pdf

checks:
	python3 code/verify.py

clean:
	latexmk -c -outdir=build paper.tex
