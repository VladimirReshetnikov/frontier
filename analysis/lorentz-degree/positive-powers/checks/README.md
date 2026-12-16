# Exact coefficient check

Run `python3 check_thresholds.py` using Python 3.11 or newer and its standard library. The output reproduces `examples.tsv`. For a byte-for-byte comparison, run `python3 check_thresholds.py | diff examples.tsv -`.

For each rational parameter p/q, the script multiplies the target polynomial by the positive integer q^m. Its coefficients are therefore integers with the same signs. The logarithmic derivative yields a three-term coefficient recurrence. Palindromicity reduces the sign check to half the coefficients. Binary search finds the first admissible multiplier power, since multiplication by 1+z preserves coefficientwise nonnegativity. Each row includes a negative coefficient index one power below the reported minimum. For the accepted power, the program checks every coefficient up to the midpoint.

Before printing the table, two independent implementations check all coefficients for five rational parameters, six multiplicities and eighteen multiplier powers. A second test compares the resulting minima against the repository's table for m = 1, 2, 5, 10, 20.

The integer thresholds and negative witness indices use exact arithmetic. The remaining columns compare these results with the rounded saddle-point expression. Its constants use 60-digit decimal arithmetic and bisection on log G. The comparison includes small multiplicities, at which the displayed ceiling can differ from the actual threshold.

The algebraic-parameter check is `python3 check_quadratic.py`. It reproduces `quadratic_examples.tsv` for c = 4√2 − 5. Each coefficient is represented by an exact pair of integers x,y for x+y√2. A squared-integer comparison gives its sign. On small polynomials the script independently verifies every coefficient using direct multiplication and checks each sign using an integer square root. In the reported range 1 ≤ m ≤ 100, the only exception to R = 2m+2 is m = 1, with R = 3.

The optional figure script requires Matplotlib. To recreate the supplied vector figure from this directory, run `python3 plot_example.py three-peaks.pdf`. The normalized quartic modulus uses its elementary trigonometric expression. The signs in the right panel come from the same exact quadratic-ring coefficients used in the table. Rows j = 0, 1, 2 have 18, 8 and 0 negative coefficients at m = 40.
