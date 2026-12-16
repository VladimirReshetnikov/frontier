.PHONY: all paper check example clean

all: paper check example

paper:
	latexmk -pdf -interaction=nonstopmode -halt-on-error fiber_spectra.tex

check:
	python3 -B verify.py

example:
	python3 -B example.py

clean:
	latexmk -c fiber_spectra.tex
