.PHONY: check paper
check:
	python3 verify.py > checks.actual
	diff -u checks.txt checks.actual
	python3 example.py > example.actual
	diff -u example.txt example.actual
	python3 path_check.py > path.actual
	diff -u path_checks.txt path.actual
	python3 solve.py tiny.json --transform --check > tiny.actual
	diff -u tiny_result.json tiny.actual
	python3 solve.py tiny.json --check > direct.actual
	diff -u tiny_result.json direct.actual
	rm -f checks.actual example.actual path.actual tiny.actual direct.actual

paper:
	pdflatex -interaction=nonstopmode -halt-on-error tour_spectra.tex
	pdflatex -interaction=nonstopmode -halt-on-error tour_spectra.tex
	pdflatex -interaction=nonstopmode -halt-on-error tour_spectra.tex
