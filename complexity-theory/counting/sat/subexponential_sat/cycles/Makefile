.PHONY: check figure

check:
	python3 code/check_cycle_surplus.py --output results/cycle_surplus_checks.json
	python3 code/verify_cyclic16.py --control --alternate --output results/cyclic16_checks.json

figure:
	python3 code/make_figure.py
