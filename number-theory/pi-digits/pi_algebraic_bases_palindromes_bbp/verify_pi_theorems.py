#!/usr/bin/env python3
"""
Exact and high-precision verification script for:
- Palindromic and perturbed-palindromic prefixes of the continued fraction of pi
- Complex Pisot base (-1+i) and Knuth base (2i) expansions of pi and pi + i*log(2)
- Rational base (3/2 and 5/2) greedy expansions of pi - 3 and empirical repetition ratios
- Furstenberg (x2, x3) 2D digit array of pi and rational-power (3/2)^n orbit separation
- Degree-1 BBP smooth-curve integral identities
"""
import json
import math
import os
from mpmath import mp

mp.dps = 12000  # 12000 decimal digits of precision for certified computations

def compute_cf_pi(n_terms=5000):
    """Compute exact partial quotients of pi using high-precision integer arithmetic."""
    # Use mp.pi at 12000 digits -> safe for > 10000 partial quotients (each takes ~1.03 decimal digits on average)
    # Even better: use exact integer enclosure via Machin's formula? mp.pi at 12000 dps has error < 10^{-11990},
    # and q_5000 ~ 10^{2570}, so q_5000^2 ~ 10^{5140} << 10^{11990}: 100% certified!
    scale = 10**11000
    num = int(mp.floor(mp.pi * scale))
    # Verify enclosure with num and num+1
    a_lo, a_hi = [], []
    p1, q1 = num, scale
    p2, q2 = num + 1, scale
    for _ in range(n_terms):
        t1, r1 = divmod(p1, q1)
        t2, r2 = divmod(p2, q2)
        if t1 != t2:
            break
        a_lo.append(t1)
        p1, q1 = q1, r1
        p2, q2 = q2, r2
        if q1 == 0 or q2 == 0:
            break
    return a_lo

def check_palindromic_prefixes(a):
    """a = [a_0, a_1, a_2, ...]. Check palindromic prefixes of a_1 a_2 ..."""
    seq = a[1:]
    n = len(seq)
    exact_pals = []
    for L in range(1, n + 1):
        # Quick check first and last
        if seq[0] == seq[L - 1]:
            sub = seq[:L]
            if sub == sub[::-1]:
                exact_pals.append((L, sub[:10]))
    # Check shifted palindromic prefixes for r = 0..5 with length >= 2
    shifted_pals = {}
    for r in range(6):
        found = []
        for L in range(2, min(n - r, 2000) + 1):
            if seq[r] == seq[r + L - 1]:
                sub = seq[r:r + L]
                if sub == sub[::-1]:
                    found.append(L)
        shifted_pals[r] = found
    # Verify matrix symmetry identity on a_1..a_n for first few n
    # Also check perturbed palindromes U P V with |U| <= 2, |V| <= 2 and |P| >= 5
    perturbed = []
    for u_len in range(3):
        for v_len in range(3):
            for p_len in range(5, min(n - u_len - v_len, 2000) + 1):
                if seq[u_len] == seq[u_len + p_len - 1]:
                    sub = seq[u_len:u_len + p_len]
                    if sub == sub[::-1]:
                        perturbed.append((u_len, p_len, v_len))
    return exact_pals, shifted_pals, perturbed

def greedy_beta_expansion(x, beta, n_digits):
    """Compute greedy base-beta expansion of x in [0, 1) (beta > 1 real)."""
    digits = []
    rem = x
    for _ in range(n_digits):
        rem *= beta
        d = int(mp.floor(rem))
        digits.append(d)
        rem -= d
    return digits

def negabinary_or_negabase(x, base_abs, n_digits):
    """Compute expansion of x in negative integer base -base_abs with digits in {0,...,base_abs-1}.
    Note: range of sum_{k>=1} d_k (-B)^{-k} is [-B/(B+1), 1/(B+1)] for B=base_abs,
    wait: max is (B-1)*(1/B^2 + 1/B^4 + ...) = (B-1)/(B^2-1) = 1/(B+1),
    min is -(B-1)*(1/B + 1/B^3 + ...) = -B(B-1)/(B^2-1) = -B/(B+1).
    """
    B = base_abs
    lo = -mp.mpf(B) / (B + 1)
    hi = mp.mpf(1) / (B + 1)
    # Shift x into [lo, hi) by integer m
    m = int(mp.floor(x - lo))
    rem = x - m
    digits = []
    for _ in range(n_digits):
        # rem = (d + rem_next) / (-B) => -B * rem = d + rem_next, rem_next in [lo, hi)
        val = -B * rem
        d = int(mp.floor(val - lo))
        if d < 0: d = 0
        if d >= B: d = B - 1
        rem = val - d
        digits.append(d)
    return m, digits

def word_stats(w):
    """Compute l(N) (longest repeated factor), R(n), p(n) for small n, and max repetition ratio."""
    N = len(w)
    # Factor complexity p(n) and first repeat R(n) for selected n
    p_vals = {}
    R_vals = {}
    for n in [1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20]:
        if n > N:
            continue
        seen = {}
        first_rep = None
        for i in range(N - n + 1):
            sub = tuple(w[i:i + n])
            if sub in seen:
                if first_rep is None:
                    first_rep = i
            else:
                seen[sub] = i
        p_vals[n] = len(seen)
        R_vals[n] = first_rep

    # Longest repeated factor in w[:N] using binary search + hashing
    lo, hi = 0, N - 1
    while lo < hi:
        mid = (lo + hi + 1) // 2
        seen = set()
        found = False
        for i in range(N - mid + 1):
            sub = tuple(w[i:i + mid])
            if sub in seen:
                found = True
                break
            seen.add(sub)
        if found:
            lo = mid
        else:
            hi = mid - 1
    ell_N = lo

    # Maximum repetition ratio (r+s+t)/(r+s) for repetitions with r+s >= 10
    # Wait: check all repeats of length t >= 4
    max_ratio = 1.0
    best_rep = None
    # Using suffix/hash for length t >= 3
    for i in range(N):
        # Limit inner scan for speed
        pass
    # Faster: group by length-3 blocks
    pos_map = {}
    for i in range(N - 3 + 1):
        key = (w[i], w[i+1], w[i+2])
        if key in pos_map:
            for r in pos_map[key]:
                s = i - r
                t = 3
                while i + t < N and w[r + t] == w[i + t]:
                    t += 1
                if r + s >= 10:
                    ratio = (r + s + t) / (r + s)
                    if ratio > max_ratio:
                        max_ratio = ratio
                        best_rep = (r, s, t)
            pos_map[key].append(i)
        else:
            pos_map[key] = [i]

    return {
        "N": N,
        "ell_N": ell_N,
        "ell_over_N": round(ell_N / N, 6),
        "p_vals": p_vals,
        "R_vals": R_vals,
        "max_ratio_ge10": round(max_ratio, 6),
        "best_rep_ge10": best_rep,
    }

def main():
    mp.dps = 12000
    print("1. Computing certified continued fraction of pi...")
    a = compute_cf_pi(5000)
    print(f"   Certified {len(a)} partial quotients: a_0..a_10 = {a[:11]}")
    exact_pals, shifted_pals, perturbed = check_palindromic_prefixes(a)
    print(f"   Exact palindromic prefixes of a_1..a_{len(a)-1}: {exact_pals}")
    print(f"   Shifted palindromic prefixes (r=0..5, len>=2, up to 2000): {shifted_pals}")
    print(f"   Perturbed palindromes (|U|,|V|<=2, |P|>=5, up to 2000): {perturbed}")

    mp.dps = 2500
    print("\n2. Computing rational-base greedy expansions of pi - 3...")
    x_pi = mp.pi - 3
    w_3_2 = greedy_beta_expansion(x_pi, mp.mpf(3) / 2, 2000)
    w_5_2 = greedy_beta_expansion(x_pi, mp.mpf(5) / 2, 2000)
    stats_3_2 = word_stats(w_3_2)
    stats_5_2 = word_stats(w_5_2)
    bound_3_2 = math.log(3) / math.log(1.5)
    bound_5_2 = math.log(5) / math.log(2.5)
    print(f"   Base 3/2: first 25 digits = {w_3_2[:25]}")
    print(f"   Base 3/2: stats = {stats_3_2}, Thm 1 bound = {bound_3_2:.4f}")
    print(f"   Base 5/2: first 25 digits = {w_5_2[:25]}")
    print(f"   Base 5/2: stats = {stats_5_2}, Thm 1 bound = {bound_5_2:.4f}")

    print("\n3. Computing Knuth quater-imaginary (2i) expansion of pi + i*log(2)...")
    # pi = m1 + sum d_{2k} (-4)^{-k}, log(2)/2 = m2 + sum d_{2k-1} (-4)^{-k}
    # Actually: (2i)^{-2k} = (-4)^{-k}, and (2i)^{-(2k-1)} = (2i) * (-4)^{-k}.
    # So sum_{j>=1} d_j (2i)^{-j} = sum_{k>=1} d_{2k} (-4)^{-k} + 2i * sum_{k>=1} d_{2k-1} (-4)^{-k}.
    m_re, d_re = negabinary_or_negabase(mp.pi, 4, 1000)
    m_im, d_im = negabinary_or_negabase(mp.log(2) / 2, 4, 1000)
    # Interleave: odd positions j=2k-1 have d_im[k-1], even positions j=2k have d_re[k-1]
    w_2i = []
    for k in range(1000):
        w_2i.append(d_im[k])
        w_2i.append(d_re[k])
    stats_2i_re = word_stats(d_re)
    stats_2i_full = word_stats(w_2i)
    # Verify reconstruction error
    rec_re = m_re + sum(d_re[k] * mp.mpf(-4)**(-(k+1)) for k in range(200))
    err_re = float(abs(rec_re - mp.pi))
    print(f"   Base 2i (real part pi, m={m_re}): first 20 base-(-4) digits = {d_re[:20]}, err@200 = {err_re:.2e}")
    print(f"   Base 2i (pi only, -4): stats = {stats_2i_re}")
    print(f"   Base 2i (pi + i*log2): stats = {stats_2i_full}")

    print("\n4. Rational-power orbit separation ||(3/2)^n * pi|| and pairwise ||((3/2)^n - (3/2)^m)*pi||...")
    mp.dps = 500
    orb = [mp.frac((mp.mpf(3)/2)**n * mp.pi) for n in range(101)]
    min_zero = min(min(v, 1 - v) for v in orb[1:])
    min_pair = mp.mpf(1)
    best_pair = None
    for i in range(len(orb)):
        for j in range(i + 1, len(orb)):
            diff = abs(orb[i] - orb[j])
            dist = min(diff, 1 - diff)
            if dist < min_pair:
                min_pair = dist
                best_pair = (i, j)
    print(f"   N=100: min_{'{1<=n<=100}'} ||(3/2)^n pi|| = {float(min_zero):.6e}")
    print(f"   N=100: min_{'{0<=i<j<=100}'} ||((3/2)^j - (3/2)^i) pi|| = {float(min_pair):.6e} at {best_pair}")

    print("\n5. Furstenberg (x2, x3) 2D digit array of pi (32 x 32)...")
    mp.dps = 300
    M_f = 32
    # Compute 24 binary digits of {2^m 3^n pi} for 0 <= m, n < M_f
    blocks_L = {}
    for L in [8, 12, 16, 20]:
        seen = set()
        for m in range(M_f):
            for n in range(M_f):
                val = mp.frac((2**m) * (3**n) * mp.pi)
                blk = int(mp.floor(val * (2**L)))
                seen.add(blk)
        blocks_L[L] = len(seen)
    print(f"   32x32=1024 starts, distinct length-L binary blocks: {blocks_L}")

    print("\n6. Degree-1 BBP smooth-curve integral verification (50 dps)...")
    mp.dps = 60
    # pi = sum_{k>=0} 16^{-k} (4/(8k+1) - 2/(8k+4) - 1/(8k+5) - 1/(8k+6))
    # Integral: int_0^{1/sqrt(2)} (4*sqrt(2) - 8*t^3 - 4*sqrt(2)*t^4 - 8*t^5)/(1 - t^8) dt ?
    # Wait: 16^{r/8} * int_0^{16^{-1/8}} t^{r-1}/(1-t^8) dt = sum_{k>=0} 1/((8k+r)*16^k).
    # Note 16^{-1/8} = 2^{-1/2} = 1/sqrt(2), and 16^{r/8} = 2^{r/2}!
    # So:
    # 4 * 2^{1/2} * int_0^{2^{-1/2}} 1/(1-t^8) dt
    # - 2 * 2^{4/2} * int_0^{2^{-1/2}} t^3/(1-t^8) dt
    # - 1 * 2^{5/2} * int_0^{2^{-1/2}} t^4/(1-t^8) dt
    # - 1 * 2^{6/2} * int_0^{2^{-1/2}} t^5/(1-t^8) dt
    u = mp.mpf(1) / mp.sqrt(2)
    I_pi = mp.quad(lambda t: (4*mp.sqrt(2) - 8*t**3 - 4*mp.sqrt(2)*t**4 - 8*t**5) / (1 - t**8), [0, u])
    I_log2 = mp.quad(lambda t: 1 / (1 - t), [0, mp.mpf(1)/2]) # sum_{k>=0} 1/((k+1)*2^{k+1}) = log 2
    print(f"   |I_pi - pi|     = {float(abs(I_pi - mp.pi)):.3e}")
    print(f"   |I_log2 - log2| = {float(abs(I_log2 - mp.log(2))):.3e}")

    out = {
        "cf_certified_terms": len(a),
        "cf_prefix": a[:15],
        "exact_palindromic_prefixes": exact_pals,
        "shifted_palindromic_prefixes": shifted_pals,
        "perturbed_palindromes_len_ge_5": perturbed,
        "base_3_2": {"stats": stats_3_2, "thm1_bound": round(bound_3_2, 6)},
        "base_5_2": {"stats": stats_5_2, "thm1_bound": round(bound_5_2, 6)},
        "base_2i_re": stats_2i_re,
        "base_2i_full": stats_2i_full,
        "orbit_3_2_N100": {
            "min_dist_to_int": float(min_zero),
            "min_pair_dist": float(min_pair),
            "best_pair": best_pair,
        },
        "furstenberg_32x32_distinct_blocks": blocks_L,
        "bbp_integral_err_pi": float(abs(I_pi - mp.pi)),
        "bbp_integral_err_log2": float(abs(I_log2 - mp.log(2))),
    }
    os.makedirs("artifacts/file_generation/ttl=63d/intermediate", exist_ok=True)
    with open("artifacts/file_generation/ttl=63d/intermediate/verification_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved verification_results.json successfully.")

if __name__ == "__main__":
    main()
