SAT by parity tests, cyclic cores and tensor contraction

See README.md for the manuscript, weighted checks and cycle certificates.

The four checks use Python 3.10 or newer and only the standard library.
Keep the scripts together because check_grid imports check_crossing.
Run in this directory, with Python assertions enabled.

    python3 -B check_hosts.py
    python3 -B check_crossing.py
    python3 -B check_grid.py
    python3 -B check_bounds.py

The captured results are in checks.txt. Random samples use fixed seeds.
The programs check the following parts of the mathematical argument.

    check_hosts.py       Compressed parity queries and exact Boolean counts
    check_crossing.py    Integral pairing, shifts, telescoping and rank caps
    check_grid.py        Both factorizations on small four-site networks
    check_bounds.py      Affine-plane certificate and coefficient inequalities

The finite checks are intended to help reproduce the calculations in the
paper. They cover individual reductions and estimates. They do not give
an end-to-end implementation, formal verification, or time benchmarks.
