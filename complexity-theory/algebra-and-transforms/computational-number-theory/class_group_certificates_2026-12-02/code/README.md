# Certifying imaginary quadratic class groups and relations among specified classes — numerical checks

[Example guide](../README.md) · [Read the proof](../paper.pdf)

[classgroup.py](classgroup.py) · [classnum.py](classnum.py) · [subexp.py](subexp.py) · [verification_output.txt](verification_output.txt) · [verify.py](verify.py)

The local modules implement form arithmetic and the small-instance tests in the final section. The driver is verify.py. The output records finite comparisons using the supplied parameters. Empirical tolerances do not certify Input A. The odd-prime examples use exhaustive enumeration. The balanced search is tested separately in the [finite checks](../../../../arithmetic_checks.py).
