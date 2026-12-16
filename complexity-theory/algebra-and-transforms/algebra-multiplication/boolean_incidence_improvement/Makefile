.PHONY: pdf verify check clean
pdf:
	cd "../incidence_complexity" && pdflatex -interaction=nonstopmode -halt-on-error "paper.tex"
	cd "../incidence_complexity" && pdflatex -interaction=nonstopmode -halt-on-error "paper.tex"
	cd "../incidence_complexity" && pdflatex -interaction=nonstopmode -halt-on-error "paper.tex"
verify:
	python3 verify.py
check:
	sha256sum -c SHA256SUMS
clean:
	@echo "The manuscript is built in ../incidence_complexity."
