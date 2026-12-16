# CM periods over the field of all rational gamma values

Research manuscript, 12 December 2026. The PDF and TeX source are self-contained apart from the cited mathematical literature.

## Reading guide

- Sections 1–5 set up the comparison with ordinary periods and isolate the finite-level index.
- Section 6 proves integral stability of the Stickelberger lattices. This argument does not assume a transcendence theorem.
- Section 7 treats minimal Chowla–Selberg radicals, including an explicit cubic at 23 and the parity test for composite fundamental discriminants.
- Section 8 adjoins multiple zeta values and logarithms. Section 9 treats noncoherence and the minimal primes of the Tate period.
- Section 10 gives exact bounds on cohomological degree, dimension and boundary depth for presentations by smooth varieties with simple normal crossings boundary. Equation (10.7) gives the closed integral for an algebraic multiple of π³ζ(3).
- Section 11 discusses elliptic and modular coefficients and a ring of exponential periods. Section 12 summarizes the assumptions and checks.

## Logical status

The paper gives deductions from explicitly named inputs. It does not establish the general period orbit claim (O) from the December 11 monodromy preprint. The repository's formalization note excludes that claim from the scope of its Comparator statements. The numerical lower bounds over the gamma field alone can instead use the weaker rank hypothesis in Remark 5.3. The mixed Tate conclusions additionally use the path and density inputs of Section 8. The constant-exponential extension uses the separate hypothesis (E). The proofs here have not been formalized and priority is not asserted.

## Files and reproduction

- cm_gamma.tex is the single LaTeX source. References are inline and there are no external figures.
- cm_gamma.pdf is the compiled paper.
- check_lattices.py runs exact arithmetic examples using Python 3.10 or later and SymPy. Version 1.14.0 of SymPy was used for the enclosed run.
- verification.txt is the expected standard output. The checks concern finite examples and cannot establish the transcendence hypotheses or the general theorems.

Run the following in the extracted directory with a standard TeX Live installation including Latin Modern, amsfonts, amsmath, mathtools, microtype, booktabs, fancyhdr, needspace, xcolor, hyperref and bookmark.


```sh
pdflatex -interaction=nonstopmode -halt-on-error cm_gamma.tex
pdflatex -interaction=nonstopmode -halt-on-error cm_gamma.tex
pdflatex -interaction=nonstopmode -halt-on-error cm_gamma.tex
python3 check_lattices.py > run.txt
diff -u verification.txt run.txt
```

Use Python with assertions enabled. Recompiling the manuscript requires neither Python nor network access.
