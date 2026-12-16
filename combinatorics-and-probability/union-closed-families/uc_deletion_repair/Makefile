.PHONY: all audit clean
all: paper.pdf
paper.pdf: paper.tex
	pdflatex -interaction=nonstopmode -halt-on-error paper.tex
	pdflatex -interaction=nonstopmode -halt-on-error paper.tex
audit:
	python3 verify.py | tee verification.txt
clean:
	rm -f paper.aux paper.log paper.out
