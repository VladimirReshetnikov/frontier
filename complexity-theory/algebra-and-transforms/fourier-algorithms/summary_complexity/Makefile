.PHONY: paper check figures clean

paper:
	python build.py

check:
	python code/verify.py --json verification/reference_checks.json
	python code/verify_exponents.py > verification/exponent_checks.json

figures:
	python make_figures.py

clean:
	rm -f summary_complexity.aux summary_complexity.log summary_complexity.out summary_complexity.toc summary_complexity.fdb_latexmk summary_complexity.fls summary_complexity.xdv
