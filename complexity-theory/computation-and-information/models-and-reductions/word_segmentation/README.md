# Two-way state costs of word segmentation

[Topic](../README.md) · [Theorem overview](../../../complexity-overview.pdf)

**Study 57** · [PDF](word_segmentation.pdf) · [TeX source](word_segmentation.tex)

Kleene star, projection and identifying two letters incur double-exponential deterministic state costs.

## Fixed powers and unrestricted cuts

[Study 265](../hidden_cuts/README.md) answers the square question raised here. Fixed powers have a deterministic two-way upper bound of 2^O(n log n) states, whereas the paper also sharpens the double-exponential rate for binary Kleene star. Compare [Study 264](../two_way_ambiguity/README.md) for a separation involving accepting computations.

## Files

- [`checks.txt`](checks.txt)
- [`README.txt`](README.txt)
- [`verify.py`](verify.py)
