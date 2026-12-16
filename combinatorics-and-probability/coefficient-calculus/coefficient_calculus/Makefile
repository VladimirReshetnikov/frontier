.PHONY: all paper check clean

all: paper check

paper:
	pdflatex -interaction=nonstopmode -halt-on-error coefficient_calculus_extensions.tex
	pdflatex -interaction=nonstopmode -halt-on-error coefficient_calculus_extensions.tex
	pdflatex -interaction=nonstopmode -halt-on-error coefficient_calculus_extensions.tex

check:
	python3 code/run_all.py

clean:
	rm -f coefficient_calculus_extensions.aux coefficient_calculus_extensions.log coefficient_calculus_extensions.out coefficient_calculus_extensions.toc
