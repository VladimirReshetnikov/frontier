# Block complexity in π and digit frequencies in its multiples

Research manuscript dated 13 December 2026. The PDF and its self-contained LaTeX source have the same stem, pi_local_blocks. All figures and references are embedded in the source.

## Reading guide

* Sections 1–3 prove a finite window bound for π. The short route uses Yu's denominator estimate. The paper credits Yu for the global lower limit of three.
* Sections 4–6 treat simultaneous rational approximation, a distribution theorem for consecutive multiples, and edit distance for π itself. Section 6 ends with an application to binary codings of circle rotations.
* Sections 7–9 include the geometric and determinant arguments for the quantitative estimate, adapted in part from the supplied manuscript on digit changes.
* Section 10.1 proves that the edit distance test with a fixed vocabulary threshold is strictly weaker than normality. It also explains how normal numbers can fail the separate test on growing word lengths.
* Section 11 gives an explicit BBP error bound and the cancellation estimate still needed for base 16. The manuscript does not establish simple normality or normality for π.

## Reproduction

With Tectonic and the required TeX packages available, run

    tectonic pi_local_blocks.tex

For finite checks, use standard Python 3.10 or newer with assertions enabled from this directory. No third-party modules or digit downloads are needed.

    python3 check.py
    python3 width.py 128
    python3 width.py 64 --base 10
    python3 width.py 12 --concatenate

The first command should reproduce checks.txt. It covers short words and walks in the finite graph argument, sharpness examples, arithmetic margins, BBP enclosures and continued fractions. These finite tests do not constitute a formal verification of the paper.

The other commands select the width using Section 4.4. A successful test gives an upper bound on the small-divisor quantity D(N,M). If no candidate passes at a small input, the program reports a fallback without a certificate. The concatenation option uses the input as the stage number m from Section 5.3 and selects the corresponding prefix length. Neither mode enumerates all the multipliers.

To verify the original files before rebuilding, run

    sha256sum -c SHA256SUMS
