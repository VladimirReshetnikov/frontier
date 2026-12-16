# Exact finite checks

Run with Python 3.10 or later, using only its standard library:

```sh
python code/verify.py
```

The script writes `checks/finite_results.json` inside the package. The default run takes about one
second in the current environment. It uses no floating-point value of pi, no
external mathematical package, and no network access.

## Certification method

Machin's identity gives

\[
\pi=16\arctan(1/5)-4\arctan(1/239).
\]

For each arctangent, the script encloses every term of its alternating power
series by integers divided by `2^2048`. It stops immediately before the first
term smaller than one scaled unit. The alternating-series remainder has that
term's sign and no greater magnitude; an outward interval of width one scaled
unit encloses it. Combining the two intervals with the signs in Machin's identity
gives the explicit rational endpoints recorded in the JSON certificate in `checks/finite_results.json`.

The arctangent sums use 439 and 129 terms. The resulting enclosure has width
`7560 / 2^2048`. Every floor used below is certified by computing it at both
rational endpoints and requiring agreement. There are 6,622 successful floor
checks. The largest integer multiplier has 1,324 bits, leaving 724 bits beyond
that size in the fixed-point enclosure. The script fails instead of guessing if
any endpoints disagree.

The mixed-radix section additionally propagates the rational interval through
the recurrence `x <- r*x - a`. Each digit is checked both this way and from the
difference of consecutive product-times-pi floors.

## Additive checks

For each row put `m = floor(n/d)` and

\[
B_i=\left\lfloor 2^n\{2^{di}\pi\}\right\rfloor,
\qquad 0\le i<m.
\]

Here `d` is the stride. The primary example is `d=1,h=2`: consecutive binary
windows. The secondary example is `d=2,h=3`; `d=2,h=2` is also recorded.

All unordered multisets of `h` indices, allowing repeated indices, are enumerated.
Their sums are reduced modulo `2^n`. A collision is nontrivial precisely when
two different index multisets give the same residue. Every collision affects
the reported exact counts; up to twelve witnesses are retained in the JSON.

The ordered additive energy is the number of pairs of ordered `h`-tuples with
equal sum modulo `2^n`. Each multiset is weighted by its number of orderings.
Thus the computation accounts for trivial permutation coincidences and repeated
indices exactly. The minimal possible energies are

\[
E_2^{\min}=m+4\binom m2=2m^2-m,
\]

\[
E_3^{\min}=m+9m(m-1)+36\binom m3
=6m^3-9m^2+4m.
\]

### Consecutive binary blocks: d=1, h=2

| n | m | Distinct multiset sums | Nontrivial collision pairs | Actual ordered energy | Minimal ordered energy |
|---:|---:|---:|---:|---:|---:|
| 16 | 16 | 135 | 1 | 504 | 496 |
| 32 | 32 | 528 | 0 | 2,016 | 2,016 |
| 64 | 64 | 2,080 | 0 | 8,128 | 8,128 |
| 128 | 128 | 8,256 | 0 | 32,640 | 32,640 |
| 256 | 256 | 32,896 | 0 | 130,816 | 130,816 |

The small case `n=16` is **not** Sidon. The exact collision is

\[
B_0+B_6=9279+4058=13337,
\]

\[
B_9+B_{15}=32469+46404=78873
\equiv13337\pmod{65536}.
\]

Both multisets have two orderings, so merging their residue buckets increases
the energy by `4^2 - 2^2 - 2^2 = 8`, from 496 to 504. This finite exception is
compatible with an eventual asymptotic assertion; it also shows why the
computation must record actual collisions rather than assume the conclusion.

### Stride two: d=2

| n | h | m | Distinct multiset sums | Nontrivial collision pairs | Actual ordered energy | Minimal ordered energy |
|---:|---:|---:|---:|---:|---:|---:|
| 16 | 2 | 8 | 36 | 0 | 120 | 120 |
| 16 | 3 | 8 | 120 | 0 | 2,528 | 2,528 |
| 32 | 2 | 16 | 136 | 0 | 496 | 496 |
| 32 | 3 | 16 | 816 | 0 | 22,336 | 22,336 |
| 64 | 2 | 32 | 528 | 0 | 2,016 | 2,016 |
| 64 | 3 | 32 | 5,984 | 0 | 187,520 | 187,520 |
| 128 | 2 | 64 | 2,080 | 0 | 8,128 | 8,128 |
| 128 | 3 | 64 | 45,760 | 0 | 1,536,256 | 1,536,256 |
| 256 | 2 | 128 | 8,256 | 0 | 32,640 | 32,640 |
| 256 | 3 | 128 | 357,760 | 0 | 12,435,968 | 12,435,968 |

The JSON contains every `B_i`, exact counts, collision flags, and energy values.
The absence of collisions in these finite cases supplies no effective
threshold for the asymptotic theorem.

## Signatures of smooth multiples

For every distinct positive integer `u = 2^a 3^b <= 2^T`, with `a,b >= 0`,
the script computes the first `L` binary digits of `{u*pi}`, where `L = T` and
`L = 2T`. Identical signatures are detected exactly.

| T | Number of smooth multipliers | Collision pairs, L=T | Collision pairs, L=2T |
|---:|---:|---:|---:|
| 16 | 95 | 0 | 0 |
| 32 | 350 | 0 | 0 |
| 64 | 1,345 | 0 | 0 |

The complete multiplier/signature table for each case is included in the JSON.
This is a finite separation observation, not a uniform-distribution test.

## Labeled mixed-radix blocks

Starting with `x_0 = pi - 3`, compute

\[
a_i=\lfloor r_i x_i\rfloor,\qquad
x_{i+1}=r_i x_i-a_i,
\qquad 0\le i<1024.
\]

A labeled symbol is the pair `(r_i,a_i)`. Labels matter: equal digits read in
different radices need not describe the same real cylinder.

The longest repeated labeled block is found by exact sorting of all suffixes
and taking the largest common-prefix length of adjacent suffixes. Every shared
prefix forms a consecutive interval in the sorted suffix list, so this finds
the global longest repeat. Overlapping occurrences are allowed.

| Radix schedule | Longest repeated labeled block | Zero-based starting positions |
|---|---:|---|
| Alternating 2,3 | 12 | 719 and 781 |
| `2 + parity(bit_count(i))` (Thue-Morse choice) | 11 | 773 and 853 |

Both schedules use 512 copies of each radix in this prefix. All radices, digits,
and the repeated labeled-block witnesses are saved in the JSON.

## Standalone 65,536-bit prefix certificate

The companion script independently certifies the binary fractional prefix used
by the larger edit-certificate computations:

```sh
python code/certify_prefix.py
```

It imports the integer interval routine from `verify.py` and uses 65,664 bits
of precision, with 128 guard bits. The arctangent sums contain 14,137 and 4,155
terms. The final rational enclosure has width `242832 / 2^65664`; its endpoints
give the same value of `floor(2^65536*pi)`. Subtracting the integer part yields
all 65,536 fractional bits. A recorded run completed in about ten seconds.

Outputs:

- `data/pi_binary_65536.txt`: 65,536 binary digits and one final newline.
- `data/pi_binary_65536_certificate.json`: the rational enclosure endpoints,
  the agreed scaled floor, and SHA256 hashes. Large integers are hexadecimal
  strings, avoiding Python's decimal integer-conversion length limit.

The generated file is byte-for-byte identical to `pi_binary.txt` in the supplied
`pi_sparse_blocks(3).zip` attachment. Both files contain 65,537 bytes and have
SHA256

```text
7b37d46f57e7d0c2b77e95f40d6b09131042e689b9492db2e2a1c0b1f9d02801
```

The optional `--compare PATH` argument records such a comparison. Neither the
certification algorithm nor its default execution needs the attachment.

## Edit certificates on the independently certified prefix

The supplied 65,536-bit prefix was independently regenerated before these
certificates were rerun. With `k0=1`, every target word under consideration
has at most `C*k` distinct factors of length `k`, for every `k>=1`.
Disjoint source cells certify the following lower bounds on ordinary
insertion/deletion/substitution distance, regardless of the target length:

| Complexity coefficient C | Source interval [0,65536) | Source interval [256,65536) |
|---:|---:|---:|
| 1 | 1,122 | 1,109 |
| 2 | 747 | 739 |
| 3 | 560 | 554 |
| 10 | 203 | 201 |

These are certified lower bounds, not claims that the exact optimal distances
have been computed. Each cell's factor counts are checked by direct enumeration.
The suffix-automaton prefix-repeat routine was also checked against brute force
in 4,097 small prefix cases. There were 10,166 exhaustive finite alignment
checks. The fresh `checks/edit_certificates.json` matches the earlier run
on the supplied identical digit file in every field other than the input
pathname. The package contains the rerun on the independently certified data.

Reproduce with:

```sh
python3 code/edit_certificate.py data/pi_binary_65536.txt --output checks/edit_certificates.json
```

## Exact small resonance counts

`code/resonances.py` uses iterative convolution of integer `Counter` objects
for ordered-sum distributions, plus unordered-multiset enumeration. It does
not enumerate a large Cartesian product of ordered tuples. For bases 2 and 3,
N=4,8,16, and each 0<=r,s<=4, it counts exactly the relations

\[
 b^{i_1}+\cdots+b^{i_r}=b^{j_1}+\cdots+b^{j_s},
 \qquad 0\le i_a,j_c<N.
\]

The empty relation has count one; a nonempty positive side cannot equal an
empty side. Balanced trivial relations are counted with all orderings and
repeated indices. Some balanced relations are genuinely nontrivial because
powers carry: for base two, `1+1+4=2+2+2`; for base three,
`1+1+1+9=3+3+3+3`. These are retained, rather than replacing all exact
resonances by permutation matches.

| Base | N | R(2,2) | R(3,3) | R(4,4) | Nontrivial ordered R(3,3) | Nontrivial ordered R(4,4) |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 4 | 28 | 286 | 3,596 | 30 | 880 |
| 2 | 8 | 120 | 2,834 | 96,520 | 306 | 30,096 |
| 2 | 16 | 496 | 24,058 | 1,695,680 | 1,722 | 397,264 |
| 3 | 4 | 28 | 256 | 2,764 | 0 | 48 |
| 3 | 8 | 120 | 2,528 | 66,952 | 0 | 528 |
| 3 | 16 | 496 | 22,336 | 1,301,440 | 0 | 3,024 |

Unequal-order resonances are recorded too, with witnesses whenever nonzero.
The complete table is in `checks/resonances.json` and can be regenerated by:

```sh
python3 code/resonances.py
```

These are combinatorial counts. They do not numerically verify a limiting
Gaussian distribution or an asymptotic error constant.

## Scope

The calculations certify these finite data. They do not independently verify
the imported curve-period Subspace Theorem, prove an asymptotic limit, or
establish normality of pi. The proof of any asymptotic result belongs to the
mathematical argument in the paper.
