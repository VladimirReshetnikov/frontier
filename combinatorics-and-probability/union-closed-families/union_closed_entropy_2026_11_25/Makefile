.PHONY: pdf verify clean

pdf:
	latexmk -pdf -interaction=nonstopmode -halt-on-error union_closed_entropy.tex

verify:
	python3 artifacts/finite_bounds.py
	python3 artifacts/audit_entropy_extrema.py

clean:
	latexmk -c union_closed_entropy.tex
