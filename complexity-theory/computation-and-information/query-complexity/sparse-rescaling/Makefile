.PHONY: checks clean

paper.pdf: paper.tex
	latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build paper.tex
	cp build/paper.pdf paper.pdf

checks:
	python3 code/verify_f4_ambiguity.py
	python3 code/verify_optimal_design.py --max-n 10
	python3 code/verify_likelihood.py
	python3 code/verify_joint_converse.py

clean:
	latexmk -c -outdir=build paper.tex
