.PHONY: all pdf verify
all: verify pdf
pdf:
	cd "../pfaffian_monoid_complexity" && pdflatex -interaction=nonstopmode -halt-on-error "paper.tex"
	cd "../pfaffian_monoid_complexity" && pdflatex -interaction=nonstopmode -halt-on-error "paper.tex"
	cd "../pfaffian_monoid_complexity" && pdflatex -interaction=nonstopmode -halt-on-error "paper.tex"
verify:
	python3 verify.py > verification.json
	cat verification.json
