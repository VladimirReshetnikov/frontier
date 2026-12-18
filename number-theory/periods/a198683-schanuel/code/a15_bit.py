"""The last undecided n = 15 coincidence, in closed form.
X = V12[57]^i, V12[57] = i^W, W = V11[57] = exp(B653).
Re X = exp(-pi*u/2) * cos(pi*v/2), u = Re W reduced mod 4 into (-2, 2], v = Im W mod 4.
(i^X)^i == (i^i)^X  iff  Re X in (-2, 2].
Prints the size of W, the bits needed to know u and v, and the heuristic probability."""
import sys; sys.set_int_max_str_digits(0)
from flint import acb, arb, ctx
from mpmath import mp, quad, pi, exp, asin, log
ctx.prec = 800
i = acb(0, 1)
def tw(s):
    # parse fully parenthesised tower
    if s == "i": return i
    d = 0
    for p, ch in enumerate(s[1:-1], 1):
        if ch == "(": d += 1
        elif ch == ")": d -= 1
        elif ch == "^" and d == 0:
            a, b = s[1:p], s[p+1:-1]
            return (tw(b) * tw(a).log()).exp()
# V11[57] = i^(i^(i^(((i^i)^i)^(i^((i^i)^(i^i))))))
Y = tw("(i^(i^(((i^i)^i)^(i^((i^i)^(i^i))))))")         # level 10, |Y| ~ 1e35
B653 = Y * (i.log())                                       # exponent of W = i^Y
print("Y = V10 value (exponent base of W):", Y.real.str(8), Y.imag.str(8))
print("B653 = Log-exponent of W:", B653.real.str(8), B653.imag.str(8))
bits = B653.real / arb(2).log()
print("log2 |W| = Re B653 / ln 2 =", bits.str(6), "-> bits of Y needed to fix Re W, Im W mod 4")
mp.dps = 20
f = lambda A: 1 if exp(-A) <= 2 else (2/pi)*asin(2/exp(-A))
print("heuristic P[Re X in (-2,2]] =", quad(f, [-pi, -log(2), pi]) / (2*pi))
