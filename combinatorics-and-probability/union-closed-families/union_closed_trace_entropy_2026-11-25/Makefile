.PHONY: all check pdf clean
all: check pdf
check:
	python3 certify.py
	python3 audit.py
pdf:
	pdflatex -interaction=nonstopmode -halt-on-error paper.tex
	pdflatex -interaction=nonstopmode -halt-on-error paper.tex
clean:
	rm -f paper.aux paper.log paper.out
