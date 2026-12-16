.PHONY: paper verify clean
paper:
	pdflatex -interaction=nonstopmode -halt-on-error anisotropic_propeller.tex
	pdflatex -interaction=nonstopmode -halt-on-error anisotropic_propeller.tex
verify:
	python3 verify_and_plot.py > verification.txt
	python3 verify.py > quadrature.txt
clean:
	rm -f anisotropic_propeller.aux anisotropic_propeller.log anisotropic_propeller.out build.log
