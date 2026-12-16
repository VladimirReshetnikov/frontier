Barnes G third log derivative: 128 absolute bits for rational x >= 1
=================================================================
report.pdf / report.tex: finite certificate and mathematical proof.
python3 barnes.py: regenerate and verify the exact certificate.
python3 barnes.py 7/3: return a rational on the 2^-129 grid.
python3 benchmark.py: reproduce CPython Fraction timings with precomputed
coefficients on both sides. CPU/platform, sample set, timing and checks are in
the benchmark script and log. No target Lean runtime is claimed.

Run python3 rational_tail.py for the 16-row quotient variant on pages 3-4.
The 42-term sampler is 20 original rows plus 22 terms in one endpoint
polynomial. For a smaller unrounded error, barnes.value(x, k=22) adds one
coefficient. Both are certified by the same replay. For the finite-cutoff
bridge, if b >= 1 then |F_x(b)| <= 2 sum_i(|a[2,i]|+|a[3,i]|)/b because
x-1 <= b for the endpoints here. The included implementation is an ordinary
Python program, not a kernel-checked iPRA/Lean development.
