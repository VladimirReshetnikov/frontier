.PHONY: pdf check clean

pdf:
	cd ../sat_adaptive_bounds/report && latexmk -pdf -no-shell-escape -interaction=nonstopmode -halt-on-error report.tex

check:
	python3 code/verify_all.py

clean:
	cd ../sat_adaptive_bounds/report && latexmk -c report.tex
