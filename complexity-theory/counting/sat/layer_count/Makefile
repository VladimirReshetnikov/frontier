PYTHON ?= python3
.PHONY: check paper hashes

check:
	@$(PYTHON) -B circuit.py
	@$(PYTHON) -B checks.py
	@$(PYTHON) -B stress.py

paper:
	@if command -v tectonic >/dev/null 2>&1; then \
		tectonic layer_count.tex; \
	else \
		for i in 1 2 3; do pdflatex -halt-on-error -interaction=nonstopmode layer_count.tex || exit 1; done; \
	fi

hashes:
	@sha256sum --check SHA256SUMS
