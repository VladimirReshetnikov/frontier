PYTHON ?= python3
CXX ?= c++
LATEX ?= pdflatex

.PHONY: all pdf verify figure clean

all: pdf

pdf:
	$(LATEX) -interaction=nonstopmode -halt-on-error union_closed_extensions.tex
	$(LATEX) -interaction=nonstopmode -halt-on-error union_closed_extensions.tex
	$(LATEX) -interaction=nonstopmode -halt-on-error union_closed_extensions.tex

verify:
	mkdir -p build data
	$(CXX) -std=c++20 -O2 code/certify_local_fibres.cpp -o build/certify_local_fibres
	./build/certify_local_fibres > data/local_fibres.txt
	$(CXX) -std=c++20 -O2 code/audit_six_independent.cpp -o build/audit_six_independent
	./build/audit_six_independent > data/six_independent.json
	$(PYTHON) code/check_type_polytopes.py
	$(PYTHON) code/audit_collision_graphs.py > data/collision_graph_output.txt
	$(PYTHON) code/certify_generator_extension.py > data/generator_output.txt
	$(PYTHON) code/check_constructions.py > data/construction_output.txt
	$(PYTHON) code/certify_finite_example.py > data/finite_example_output.txt

figure:
	$(PYTHON) code/make_figure.py

clean:
	rm -f union_closed_extensions.aux union_closed_extensions.log union_closed_extensions.out union_closed_extensions.toc
	rm -rf build
