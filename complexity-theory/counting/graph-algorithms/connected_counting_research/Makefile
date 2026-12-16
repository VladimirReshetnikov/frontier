.PHONY: pdf verify clean
pdf:
	cd "../connectivity_complexity_breakthrough" && pdflatex -interaction=nonstopmode -halt-on-error "paper.tex"
	cd "../connectivity_complexity_breakthrough" && pdflatex -interaction=nonstopmode -halt-on-error "paper.tex"
	cd "../connectivity_complexity_breakthrough" && pdflatex -interaction=nonstopmode -halt-on-error "paper.tex"
verify:
	python3 verify.py
clean:
	@echo "The manuscript is built in ../connectivity_complexity_breakthrough."
	rm -rf __pycache__
