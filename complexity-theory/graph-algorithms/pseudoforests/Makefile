PY ?= python3

check:
	$(PY) -B verify.py > reproduced.txt
	diff -u checks.txt reproduced.txt
	$(PY) -B frobenius_check.py
	$(PY) -B demo.py

paper:
	pdflatex -interaction=nonstopmode -halt-on-error pseudoforests.tex
	pdflatex -interaction=nonstopmode -halt-on-error pseudoforests.tex
	pdflatex -interaction=nonstopmode -halt-on-error pseudoforests.tex

hashes:
	sha256sum -c SHA256SUMS

.PHONY: check paper hashes
