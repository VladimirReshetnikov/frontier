.PHONY: all pdf verify clean

all: pdf verify

pdf: bounded_degree_counts.pdf

bounded_degree_counts.pdf: bounded_degree_counts.tex
	pdflatex -interaction=nonstopmode -halt-on-error bounded_degree_counts.tex
	pdflatex -interaction=nonstopmode -halt-on-error bounded_degree_counts.tex

verify:
	python3 -B verify.py

clean:
	rm -f *.aux *.log *.out *.toc page_preview*.png
