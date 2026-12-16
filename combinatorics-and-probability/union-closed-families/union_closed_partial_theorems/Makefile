.PHONY: pdf verify figures clean

pdf:
	latexmk -pdf -interaction=nonstopmode -halt-on-error paper.tex

verify:
	python3 high_girth/certify_high_girth.py --check high_girth/certificate.json
	python3 high_girth/audit_selected_transitions.py
	python3 code/certify_bounds.py
	python3 code/check_finite_models.py

figures:
	python3 code/make_figure.py

clean:
	latexmk -c paper.tex
