.PHONY: all pdf check
all: check pdf
pdf:
	cd "../affine_defect_arbitrary_spectra" && pdflatex -interaction=nonstopmode -halt-on-error "paper.tex"
	cd "../affine_defect_arbitrary_spectra" && pdflatex -interaction=nonstopmode -halt-on-error "paper.tex"
	cd "../affine_defect_arbitrary_spectra" && pdflatex -interaction=nonstopmode -halt-on-error "paper.tex"
check:
	python3 verify.py > verification.json
