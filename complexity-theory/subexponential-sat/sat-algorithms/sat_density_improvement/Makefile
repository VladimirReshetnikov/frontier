.PHONY: all pdf verify clean

all: verify pdf

pdf:
	cd ../eth_density_refinement && latexmk -pdf -no-shell-escape -interaction=nonstopmode -halt-on-error report.tex

verify:
	python3 code/verify_components.py --output verification_results.json

clean:
	cd ../eth_density_refinement && latexmk -c report.tex
