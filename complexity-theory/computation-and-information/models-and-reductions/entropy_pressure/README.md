# Computing entropy rates and matrix pressure

[Models and reductions](../README.md) · [Read the paper](entropy_pressure.pdf) · [LaTeX](entropy_pressure.tex) · [Build and examples](README.txt)

**Study 317.** Start with Section 1 for the precision model and Section 10 for the parameter table. Sections 2–4 compress positive moments to compute long-block entropies and rates for fixed hidden dimension, allowing zeros. Section 5 fixes only the positive target dimension for expected log growth. Section 6 encodes a clause histogram in a four-symbol source, even with a prescribed dyadic relative distance from the uniform row. The counting reduction needs high precision. Section 7 treats planar sofic carpets. Sections 8–9 ask which exact expressions are possible.

| Check | What it illustrates |
| --- | --- |
| [Moments](check_moments.py) | Positive compression and repeated squaring |
| [Resets](check_reset.py) and [blocks](check_hardness.py) | Inverting the four-symbol and binary examples. The reset example uses the wider constant-factor range in Section 10. |
| [Carpets](check_carpet.py) | Encoding large edge multiplicities |
| [Two-state rates](check_rates.py) | Rational enclosures for the infinite series |

Compare [binary channel extrema](../../population-recovery/binary_information_channels_2026-12-03/README.md) for a different entropy question and [scalar attention](../../../matrices/matrix-products/attention-loss/README.md) for the companion exact gate-count argument.
