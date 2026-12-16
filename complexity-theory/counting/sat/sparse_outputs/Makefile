.PHONY: check paper integrity
check:
	@set -eu; f=$$(mktemp); trap 'rm -f "$$f"' EXIT; \
	for p in sketch.py verify.py algebra.py network.py; do python3 -B "$$p" >> "$$f"; done; \
	diff -u checks.txt "$$f"; cat "$$f"

paper:
	@set -e; for i in 1 2 3; do pdflatex -halt-on-error -interaction=nonstopmode sparse_outputs.tex; done

integrity:
	sha256sum -c SHA256SUMS
