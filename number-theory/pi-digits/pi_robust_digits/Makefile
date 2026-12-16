.PHONY: all check pdf clean
all: check pdf

check:
	python code/verify_edit_certificates.py
	python code/verify_ternary_threshold.py

pdf:
	@if command -v tectonic >/dev/null 2>&1; then \
		tectonic --keep-logs pi_robust_digits.tex; \
	else \
		latexmk -pdf -interaction=nonstopmode -halt-on-error pi_robust_digits.tex; \
	fi

clean:
	rm -f pi_robust_digits.aux pi_robust_digits.log pi_robust_digits.out pi_robust_digits.toc pi_robust_digits.xdv pi_robust_digits.fdb_latexmk pi_robust_digits.fls
