.PHONY: all pdf check demo clean

all: pdf check

pdf:
	@if command -v tectonic >/dev/null 2>&1; then \
		tectonic -X compile --keep-logs --keep-intermediates local_bilinear.tex; \
	else \
		latexmk -pdf -interaction=nonstopmode -halt-on-error local_bilinear.tex; \
	fi

check:
	python3 evaluator/verify.py
	python3 structural_checks/verify_conditioning.py

demo:
	python3 evaluator/demo.py

clean:
	rm -f local_bilinear.aux local_bilinear.bbl local_bilinear.blg local_bilinear.fdb_latexmk local_bilinear.fls local_bilinear.log local_bilinear.out local_bilinear.toc local_bilinear.xdv local_bilinear.synctex.gz
