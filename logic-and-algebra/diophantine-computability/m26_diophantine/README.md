# A Diophantine equation for the beeps of M26

Read **m26.pdf** for the theorem and proof. The source is **m26.tex**. The polynomial parameters and all unknowns range over the nonnegative integers.

| Item | Contents |
|---|---|
| explicit/event_rank_time.expanded.json | All 3,055 nonzero terms of the degree-four polynomial representing the exact beep rank and time |
| explicit/event_time.expanded.json | All 2,403 nonzero terms of the degree-four polynomial representing exact beep time |
| explicit/event_rank_time.json and explicit/event_time.json | The same two polynomials as sums of squares, with named variables |
| explicit/generate_equations.py and explicit/check_equations.py | Deterministic generators and tests for the quartics |
| trace_checks/ | An independent simulation and directly evaluable finite-horizon polynomials, including one complete numerical witness |

For example, at rank 3 the ranked equation has solutions precisely at time 55. Each nonempty fiber has many auxiliary witnesses. As the positive rank varies, all fibers are nonempty, but Peano arithmetic cannot prove that universal assertion. The paper also explains why closed polynomial unsolvability cannot characterize M26 recurrence over PA, and how a separate single-fold representation relates recurrence to counting all solutions.

## Reproduce

From this directory, run the following commands with Python 3.10 or later. They use only the standard library.

~~~sh
python3 explicit/check_equations.py
python3 trace_checks/verify_events.py --self-test
python3 trace_checks/horizon_polynomial.py --self-test
python3 trace_checks/horizon_polynomial.py 1 11 --read trace_checks/witness_1_11.json
~~~

The first check regenerates both representations of each fixed quartic byte for byte. The last command evaluates the enclosed 93-coordinate witness for the first beep at time 11 in the separate time-unrolled polynomial. The finite-horizon construction can materialize individual witnesses. The proof of existence for the very large Pell witnesses of the fixed quartics is mathematical. The component README files describe the data formats and tests.

To compile the paper, run the following twice with a standard LaTeX distribution.

~~~sh
pdflatex -halt-on-error m26.tex
~~~

Source revisions, clickable primary references, weak base theories, and proof status appear in the paper. No extra data or network access is needed for the Python checks.
