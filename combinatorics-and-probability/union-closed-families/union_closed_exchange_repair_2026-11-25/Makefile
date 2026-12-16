.PHONY: pdf verify
pdf:
	pdflatex -interaction=nonstopmode -halt-on-error paper.tex
	pdflatex -interaction=nonstopmode -halt-on-error paper.tex
verify:
	python3 verify.py > verification-new.json
	diff -u verification.json verification-new.json
