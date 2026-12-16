.PHONY: all verify clean
all:
	latexmk -pdf -interaction=nonstopmode -halt-on-error union_closed_extensions.tex

verify:
	python3 verify_all.py

clean:
	latexmk -c union_closed_extensions.tex
