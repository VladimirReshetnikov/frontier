# Checks for scalar attention

[Study guide](../README.md) · [Paper](../papers/attention_loss_complexity.pdf) · [TeX](../papers/attention_loss_complexity.tex)

- [Tied-layer tests](check_attention.py) use rational arithmetic to inspect mask ranks, reachable suffixes and simultaneous mixed derivatives. They require Python 3.9 or newer with assertions enabled.
- [Variable-label tests](verify_attention.py) use SymPy for the mixed trilinear tensor and exponent arithmetic. The [recorded results](attention_verification.json) cover the two-query, three-key example.

The checks cover finite examples. The proof of the C² extension is in Lemma 18, and the exact transcendence arguments are in Sections 2–5.
