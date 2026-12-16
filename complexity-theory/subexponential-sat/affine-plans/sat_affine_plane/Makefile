.PHONY: pdf check
pdf:
	cd ../sat_affine_contraction && latexmk -pdf -no-shell-escape -interaction=nonstopmode -halt-on-error report.tex
check:
	python3 code/reproduce.py --optimized
