.PHONY: all pdf check samples clean

all: pdf

pdf:
	pdflatex -interaction=nonstopmode -halt-on-error paper.tex
	pdflatex -interaction=nonstopmode -halt-on-error paper.tex

check:
	python3 code/verify.py
	python3 code/sample_codes.py --self-test --output results/sampler_checks.json

samples:
	python3 code/sample_codes.py --n 4 --samples 2 --seed 20261129 --output results/sample_codes_example.json

clean:
	rm -f paper.aux paper.log paper.out paper.fls paper.fdb_latexmk
