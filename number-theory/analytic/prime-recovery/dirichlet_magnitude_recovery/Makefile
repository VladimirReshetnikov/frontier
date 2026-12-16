PDF=dirichlet_magnitude_recovery.pdf

.PHONY: all check clean
all: $(PDF)

$(PDF): dirichlet_magnitude_recovery.tex $(wildcard sections/*.tex) figures/polynomial_recovery.pdf
	latexmk -pdf -interaction=nonstopmode -halt-on-error dirichlet_magnitude_recovery.tex

check:
	python3 scripts/polynomial_demo.py
	python3 scripts/finite_decoder_check.py

clean:
	latexmk -c dirichlet_magnitude_recovery.tex
