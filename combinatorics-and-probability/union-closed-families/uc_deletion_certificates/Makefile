.PHONY: pdf verify affine clean
pdf:
	pdflatex -interaction=nonstopmode -halt-on-error paper.tex
	pdflatex -interaction=nonstopmode -halt-on-error paper.tex
verify:
	python3 verify.py > verification.json
affine:
	g++ -O3 -std=c++17 affine27.cpp -o affine27
	./affine27 > affine27.txt
clean:
	rm -f paper.aux paper.log paper.out affine27
