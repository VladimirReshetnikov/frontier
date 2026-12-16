PYTHON ?= python3
PDFLATEX ?= pdflatex
.PHONY: check paper integrity
check:
	@set -eu; d=$$(mktemp -d); trap 'rm -rf "$$d"' EXIT; \
	for p in verify hierarchy table_example; do \
	  case "$$p" in verify) expected=checks.txt;; *) expected="$$p.txt";; esac; \
	  $(PYTHON) -B "$$p.py" > "$$d/$$p"; diff -u "$$expected" "$$d/$$p"; cat "$$d/$$p"; \
	done; \
	$(PYTHON) -B detour.py example.json > "$$d/demo"; diff -u example_result.json "$$d/demo"; cat "$$d/demo"
paper:
	@set -eu; for i in 1 2 3; do $(PDFLATEX) -interaction=nonstopmode -halt-on-error long_paths.tex; done
integrity:
	sha256sum -c SHA256SUMS
