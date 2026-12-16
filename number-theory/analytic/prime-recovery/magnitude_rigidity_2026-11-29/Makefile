.PHONY: paper check demo clean

paper:
	cd paper && pdflatex -interaction=nonstopmode -halt-on-error magnitude_rigidity.tex
	cd paper && pdflatex -interaction=nonstopmode -halt-on-error magnitude_rigidity.tex

check:
	python3 checks/exact_checks.py

demo:
	python3 checks/numerical_demo.py

clean:
	rm -f paper/*.aux paper/*.log paper/*.out paper/*.toc
