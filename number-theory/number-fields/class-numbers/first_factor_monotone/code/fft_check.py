"""Independent (floating point, NOT part of the proof) cross-check.
r(q) is computed directly from the class number formula with an FFT over the characters
mod q and compared with (i) the exact values of data/h1_exact.txt and (ii) the certified
enclosures of data/enclosures.csv.gz.  Usage: fft_check.py [QMAX] [extra q ...]
"""
import sys, os, math, gzip
import numpy as np
from common import primitive_root, log_G

HERE = os.path.dirname(__file__)
QMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
EXTRA = [int(a) for a in sys.argv[2:]]


def log_h1_fft(q):
    g = primitive_root(q)
    a = np.empty(q - 1, dtype=np.float64)
    v = 1
    for i in range(q - 1):
        a[i] = v
        v = v * g % q
    F = np.fft.fft(a)[1::2]            # sum_a a chi(a) over the odd characters
    return math.log(2 * q) + float(np.sum(np.log(np.abs(F) / (2 * q))))


def main():
    exact = {}
    with open(os.path.join(HERE, '..', 'data', 'h1_exact.txt')) as f:
        for line in f:
            if line.startswith('#'):
                continue
            q, h = line.split()
            exact[int(q)] = int(h)
    enc = {}
    with gzip.open(os.path.join(HERE, '..', 'data', 'enclosures.csv.gz'), 'rt') as f:
        next(f)
        for line in f:
            t = line.split(',')
            enc[int(t[0])] = (float(t[1]) - float(t[2]), float(t[5]), float(t[6]))
    qs = sorted(set([q for q in list(exact) + list(enc) if q <= QMAX] + EXTRA))
    worst_exact, n_in, n_enc, worst_dev = 0.0, 0, 0, 0.0
    for q in qs:
        lh = log_h1_fft(q)
        r = lh - log_G(q)
        if q in exact:
            # compare log h_1 with the exact integer (math.log handles big ints)
            worst_exact = max(worst_exact, abs(lh - math.log(exact[q])))
        if q in enc:
            S, lo, hi = enc[q]
            n_enc += 1
            n_in += (lo < r < hi)
            worst_dev = max(worst_dev, abs(r - S))
    print(f'{len(qs)} primes checked up to {max(qs)}')
    print(f'max |log h_1 (FFT) - log h_1 (exact)| = {worst_exact:.3e}')
    print(f'FFT value inside certified enclosure: {n_in}/{n_enc};  max |r - S_U| = {worst_dev:.4f}')
    ok = worst_exact < 1e-6 and n_in == n_enc
    print('FFT CROSS-CHECK PASSED' if ok else 'FFT CROSS-CHECK FAILED')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
