# The first two connected outdegrees at spectral spacing p sqrt(-p)

The paper answers the first concrete oriented-Cayley-walk question in the quantum-walk chapter of VladimirReshetnikov/RH. The exact case is the full additive group of three-dimensional space over a prime field, with p congruent to 3 modulo 4. The source question is pinned in reference [1] of the paper.

## Files

- cayley-outdegrees.pdf is the six-page paper.
- cayley-outdegrees.tex is its complete LaTeX source, including its bibliography.
- verification.py uses exact integer arithmetic and the Python standard library.
- verification.json records the verifier's output.

## Reproducing the checks

Run the commands from this directory, using Python 3.8 or later, with assertions enabled.

    python3 verification.py > replay.json
    diff -u verification.json replay.json

The six conic checks and the second-degree constructions evaluate the signed character sum for every additive character. The ternary census covers all sign assignments and records the connected configurations satisfying spectral divisibility. At support sizes 4 and 5 the divisibility condition implies exact spacing. The linear-orbit comparison independently identifies every ternary minimizing connection set. The incidence calculation checks the integer combination used in Section 3. The all-prime extremal assertions are proved mathematically in the paper.

## Rebuilding the paper

With a standard TeX Live installation including Latin Modern fonts, run the following command twice to resolve the references.

    pdflatex -interaction=nonstopmode -halt-on-error cayley-outdegrees.tex
