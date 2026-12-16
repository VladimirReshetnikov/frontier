.PHONY: pdf all verify verify-symbolic clean

all: pdf

pdf:
	cd "../../../../games-and-optimization/games/three_player_equilibrium" && pdflatex -interaction=nonstopmode -halt-on-error "paper.tex"
	cd "../../../../games-and-optimization/games/three_player_equilibrium" && pdflatex -interaction=nonstopmode -halt-on-error "paper.tex"
	cd "../../../../games-and-optimization/games/three_player_equilibrium" && pdflatex -interaction=nonstopmode -halt-on-error "paper.tex"

verify:
	python3 code/verify.py

verify-symbolic:
	python3 verification/check_gate.py

clean:
	@echo "The manuscript is built in ../../../../games-and-optimization/games/three_player_equilibrium."
