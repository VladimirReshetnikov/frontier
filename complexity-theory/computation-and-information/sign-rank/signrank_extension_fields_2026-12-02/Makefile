.PHONY: pdf all verify clean
all: pdf verify
pdf:
	cd "../projective_signrank_2026-12-02" && pdflatex -interaction=nonstopmode -halt-on-error "paper.tex"
	cd "../projective_signrank_2026-12-02" && pdflatex -interaction=nonstopmode -halt-on-error "paper.tex"
	cd "../projective_signrank_2026-12-02" && pdflatex -interaction=nonstopmode -halt-on-error "paper.tex"
verify:
	python3 verify.py
clean:
	@echo "The manuscript is built in ../projective_signrank_2026-12-02."
