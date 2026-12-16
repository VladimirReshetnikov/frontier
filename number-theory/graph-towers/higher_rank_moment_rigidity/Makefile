.PHONY: all check clean
all: moment_rigidity.pdf check
moment_rigidity.pdf: moment_rigidity.tex
	pdflatex -interaction=nonstopmode -halt-on-error $<
	pdflatex -interaction=nonstopmode -halt-on-error $<
check:
	python3 verify.py
clean:
	rm -f moment_rigidity.aux moment_rigidity.log moment_rigidity.out moment_rigidity.toc
