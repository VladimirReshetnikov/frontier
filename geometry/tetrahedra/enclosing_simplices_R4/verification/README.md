# Checking the four-dimensional enclosure bounds

[T59 package](../README.md) · [Paper](../enclosing_simplices_R4.pdf) · [LaTeX](../enclosing_simplices_R4.tex) · [Enclosure studies](../../README.md)

The [archived output](certificate_output.txt) combines two checks. Use the [original checksums](../SHA256SUMS) to verify the supplied files. The general upper bound in Theorem 1.1 relies on the geometric proof in the paper. The programs check specific computations and examples.

## Integer certificates

Build [verify_certificates_R4.cpp](verify_certificates_R4.cpp) with a C++17 compiler that supports signed 128-bit integers. From this directory in PowerShell, run

```powershell
g++ -std=c++17 -O3 verify_certificates_R4.cpp -o "$env:TEMP/frontier-T59.exe"
& "$env:TEMP/frontier-T59.exe"
```

| Output label | Scope | Calculation |
| --- | --- | --- |
| D · Theorem 1.4 | Central symmetry | 209 intervals in S and 166,027 segments give H ≥ 489/50 and ratio ≤ 12800/489. |
| B · Theorem 1.2 | Opposite simplex scale ν ≤ 8/9 | 395 intervals in A and 14,551 segments give H ≥ 169/20 and ratio ≤ 5120/169. |
| E · Theorem 1.5 | Equal volumes, ν = 1 | The comparison 3691⁴ < 80⁴ × 43³ × 57 yields ratio < 51200/1627 in the paper’s argument. |

**Read the threshold in the code.** The opening comment for D contains a stale value of 1959/200 and an incorrect decimal. The implemented target of 9,780,000 in millionths agrees with the paper and the log at **489/50 = 9.78**. Both the optimized build and a second GCC build with `-O2 -ftrapv` reproduced the integer output.

## Numerical checks

Run `python verify_identities_and_benchmarks.py` with NumPy and SciPy installed and assertions enabled. The [script](verify_identities_and_benchmarks.py) tests cube enclosures, the twenty-gap determinant, the thirty-arc identity and benchmarks for special bodies.

The thirty-arc calculation estimates slopes on a grid of 10,001 points. The archived arc estimate was 6.000062 and the local rerun gave 6.000067. Both are within the script’s tolerance of 0.0001 of the geometric value 6.000000. As a cross-check, splitting each arc at pairwise intersections of its affine functions and integrating the squared active slope over each interval gave agreement within 10⁻⁸. This last check used a separate local calculation.
