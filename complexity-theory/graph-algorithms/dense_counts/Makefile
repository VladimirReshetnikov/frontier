PYTHON ?= python3
CXX ?= c++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra
.PHONY: check paper enumerate hashes

check:
	@$(PYTHON) -B verify.py
	@$(PYTHON) -B labels.py
	@$(PYTHON) -B spectra.py

paper:
	@if command -v tectonic >/dev/null 2>&1; then \
		tectonic dense_counts.tex; \
	else \
		for i in 1 2 3; do pdflatex -halt-on-error -interaction=nonstopmode dense_counts.tex || exit 1; done; \
	fi

enumerate:
	@set -eu; work=$$(mktemp -d); trap 'rm -rf "$$work"' EXIT; \
	$(CXX) $(CXXFLAGS) trees.cpp -o "$$work/trees"; \
	"$$work/trees" 15 > "$$work/regenerated.csv"; \
	diff -u trees.csv "$$work/regenerated.csv"; \
	echo 'All cells of trees.csv through n=15 reproduced.'

hashes:
	@sha256sum --check SHA256SUMS
