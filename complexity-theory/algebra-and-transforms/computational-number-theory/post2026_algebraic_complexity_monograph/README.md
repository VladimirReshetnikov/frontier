# Algebraic and number-theoretic complexity

[Topic](../README.md) · [Paper](post2026_algebraic_complexity_monograph.pdf) · [LaTeX source](post2026_algebraic_complexity_monograph.tex) · [Overview](../../../complexity-overview.pdf)

Use Section 2 for Hecke corners and the links to [group convolution](../../fourier-algorithms/nonabelian_harmonic_complexity/README.md). Section 3 states the arithmetic inputs for prime witnesses. Section 4 combines the [binary-field algorithm](../../discrete-logarithms/binary-logarithms/README.md) with a separate odd-characteristic preprint.

Section 5 addresses relation lattices. Elliptic insertion requires the indicated affine-sphere evaluator from the [elliptic-curve method](../../discrete-logarithms/hexagon-source/README.md). The pairing construction needs separating characters at the appropriate exponent. Consult those hypotheses before using the running times.

The scripts check selected examples, including secants and quaternion calculations. The general rank-three evaluator and the separating-character argument require the stated mathematical hypotheses.

## Companion files

- [run_all_verifications.py](run_all_verifications.py)
- [verify_algebraic_tori_and_jacobians.py](verify_algebraic_tori_and_jacobians.py)
- [Group algebra examples](../../fourier-algorithms/nonabelian_harmonic_complexity/verify_nonabelian_complexity.py)
- [Joint orders and character generators](verify_character_generators.py) checks every full-order point over the two sample fields.
- [verify_post_erh_tensor_complexity.py](verify_post_erh_tensor_complexity.py)
- [verify_small_char_dlp_and_ec_lattices.py](verify_small_char_dlp_and_ec_lattices.py)
