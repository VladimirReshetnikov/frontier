.PHONY: pdf check

pdf:
	latexmk -pdf -interaction=nonstopmode -halt-on-error union_closed.tex

check:
	@python3 checks/check_entropy.py
	@python3 checks/verify_overlap_hulls.py
	@python3 checks/verify_overlap_examples.py
	@set -e; bin=$$(mktemp); trap 'rm -f "$$bin"' EXIT; \
	  $(CXX) -O2 -std=c++17 checks/verify_overlap_one.cpp -o "$$bin"; "$$bin"
	@python3 checks/verify_marked_four.py
	@python3 checks/check_horn.py
	@python3 checks/check_edges.py
	@python3 checks/check_trees.py
