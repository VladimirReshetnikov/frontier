PYTHON ?= python3
PDFLATEX ?= pdflatex
LEAN ?= lean

.PHONY: all papers verify verify-lean figures

all: papers

papers:
	cd papers && $(PDFLATEX) -interaction=nonstopmode -halt-on-error cycle_information.tex
	cd papers && $(PDFLATEX) -interaction=nonstopmode -halt-on-error cycle_information.tex
	cd papers && $(PDFLATEX) -interaction=nonstopmode -halt-on-error prime_sparse_recovery.tex
	cd papers && $(PDFLATEX) -interaction=nonstopmode -halt-on-error prime_sparse_recovery.tex

verify:
	$(PYTHON) code/verify_graph_rank.py
	$(PYTHON) code/verify_odd_field.py
	$(PYTHON) checks/verify_prime_example.py

verify-lean:
	cd formal && $(LEAN) K4Certificate.lean

figures:
	$(PYTHON) code/make_figures.py
