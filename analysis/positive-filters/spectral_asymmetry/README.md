# The cost of asymmetry in positive zero filters

The 12-page paper is **spectral_asymmetry.pdf**. The main theorem gives a sharp two-sided order for the extra width required to cancel all Riemann zeta zeros in a fixed-ratio height band. Section 5 characterizes the first-order changes of a uniform frequency distribution that force a quadratic cost. Sections 6 and 7 give certified improvements to both bounds on the limiting gap for square frequencies.

## Reproduce the paper

From this folder, with pdfLaTeX and the standard LaTeX packages named in the preamble, run the following command three times to resolve references.

```sh
pdflatex -interaction=nonstopmode -halt-on-error spectral_asymmetry.tex
```

Keep all four TeX files together. The bibliography is in the main file.

## Check the numerical bounds

From this folder, use ordinary Python 3.8 or newer with assertions enabled. Only the standard library is required.

```sh
python3 verification/verify_two_height.py
python3 verification/verify_square_lower.py
python3 verification/verify_square_cover.py
```

The first script checks the simpler two-height lower bound. The second checks the five-height, two-frequency lower bound, including positivity between the verification points. The third checks the upper bound from the 89 rows in **verification/square_cover.csv**, including a tail estimate valid beyond the finite interval checks. **verification/verified_output.txt** records a successful run. The checkers use rational arithmetic with rigorous enclosures for square roots and hyperbolic functions.

## Mathematical inputs

The paper builds on the strip identity and the positive-filter upper estimates in [ProveIt at commit b9eb1251039c9843e4790f0a1f3b7591a5b294d3](https://github.com/VladimirReshetnikov/ProveIt/tree/b9eb1251039c9843e4790f0a1f3b7591a5b294d3/Analysis/GeneralizedRiemannHypothesis). The earlier manuscript used for the upper estimates and the existence of the square-frequency limit is [Degree and discriminant from optimal zeta-zero filters](https://github.com/VladimirReshetnikov/ProveIt/blob/b9eb1251039c9843e4790f0a1f3b7591a5b294d3/Analysis/GeneralizedRiemannHypothesis/docs/incoming/positive_filters.zip). The paper states the specific inputs. The analytic proofs use classical counting results and are independent of the Riemann hypothesis. They are presented in mathematical prose. The Python certificates verify the numerical inequalities for squares.
