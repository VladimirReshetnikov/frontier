SIX-POWER INDEPENDENCE FOR NONUNIT PROGRESSION STEPS AT -87

report.pdf: full theorem statement, proof, and replay bounds.
report.tex: LaTeX source (compile with pdflatex).

Run node replay.js --csv with Node.js (no dependencies). checks.txt contains
the expected output. unresolved.csv lists the 4,720 inconclusive pairs.
Every pair outside this list, with both residues between 0 and 503, is
certified for all distinct lifts. An inconclusive pair can still give
independent powers and is not a counterexample. The theorem uses no
RH or GRH. This is an exact arithmetic replay, not Lean verification.
