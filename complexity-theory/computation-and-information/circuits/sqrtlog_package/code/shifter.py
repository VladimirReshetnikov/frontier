"""
Gate-level cyclic shifter of Theorem 4.2(b):

    (x, k)  |->  x * t^(k mod n)   in   F_2[t]/(t^n - 1)

built as  decoder -> fold -> [multiplier in F_2[t]] -> fold.
The multiplier in F_2[t] is the only place where Hypothesis C is used; here a
stand-in multiplier (schoolbook or Karatsuba) occupies that place, and its
gates are counted under the category 'standin_mult'.
"""
from circuits import Circuit, decoder, gf2_poly_mul_schoolbook, gf2_poly_mul_karatsuba


def build_shifter(n, multiplier="schoolbook"):
    lam = max(1, (n - 1).bit_length())            # ceil(log2 n), at least 1
    c = Circuit()
    x = c.new_inputs(n)
    k = c.new_inputs(lam)
    e = decoder(c, k)                             # 2^lam one-hot wires
    ebar = [e[j] if j + n >= len(e) else c.XOR(e[j], e[j + n]) for j in range(n)]   # t^(k mod n)
    with c.category("standin_mult"):
        if multiplier == "schoolbook":
            z = gf2_poly_mul_schoolbook(c, x, ebar)
        else:
            z = gf2_poly_mul_karatsuba(c, x, ebar)
    y = [z[j] if j + n >= len(z) else c.XOR(z[j], z[j + n]) for j in range(n)]
    return c, x, k, y, lam
