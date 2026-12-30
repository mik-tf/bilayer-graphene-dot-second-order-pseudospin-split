#!/usr/bin/env python3
"""Exact rational-arithmetic verification (zero floating point, stdlib only)
for the Hankel polynomial primitives, 2x2 free resolvent identity, and
Schur-complement doublet splitting algebra.
"""
from fractions import Fraction


def poly_eval(coeffs: list[Fraction], x: Fraction) -> Fraction:
    acc = Fraction(0)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


def main() -> None:
    print("=== [1] Exact Rational Hankel Primitive Identities ===")
    # Inner regime (0 < r <= s): K_1(t, s) = t/(2s) on [0, r]
    # int_0^r t^2 * (t/(2s)) dt = r^4/(8s)
    # (4/r^3)*(r^4/(8s)) - r/(2s) = 0 = K_3(r, s)
    for r_num, r_den in [(1, 3), (1, 2), (2, 3), (3, 4), (1, 1)]:
        for s_num, s_den in [(1, 1), (3, 2), (5, 2), (4, 1)]:
            r = Fraction(r_num, r_den)
            s = Fraction(s_num, s_den)
            if r <= s:
                integral_inner = (r ** 4) / (8 * s)
                k1 = r / (2 * s)
                k3 = Fraction(4) / (r ** 3) * integral_inner - k1
                assert k3 == Fraction(0)
                assert Fraction(0) <= k3 < k1

    # Outer regime (0 < s < r):
    # int_0^s t^3/(2s) dt + int_s^r (s*t/2) dt = s^3/8 + s*(r^2 - s^2)/4
    # (4/r^3)*I_outer - s/(2r) = s/(2r) * (1 - (s/r)^2)
    for s_num, s_den in [(1, 5), (1, 3), (1, 2), (2, 3), (3, 4)]:
        for r_num, r_den in [(1, 1), (4, 3), (2, 1), (7, 2)]:
            s = Fraction(s_num, s_den)
            r = Fraction(r_num, r_den)
            if s < r:
                i1 = (s ** 3) / 8
                i2 = s * (r ** 2 - s ** 2) / 4
                i_outer = i1 + i2
                k1 = s / (2 * r)
                k3_from_int = Fraction(4) / (r ** 3) * i_outer - k1
                k3_formula = (s / (2 * r)) * (1 - (s / r) ** 2)
                assert k3_from_int == k3_formula
                assert Fraction(0) < k3_from_int < k1
    print("PASS: Exact rational Hankel primitives verified across inner and outer sample grids.")

    print("\n=== [2] Exact Rational 2x2 Free Resolvent (H_0(p) - E)^(-1) ===")
    for D in [Fraction(1, 2), Fraction(1), Fraction(7, 4)]:
        for E in [Fraction(0), Fraction(1, 3), D - Fraction(1, 100)]:
            for p in [Fraction(1, 10), Fraction(1, 2), Fraction(2)]:
                # M = [[D - E, p^2], [p^2, -D - E]]
                a11, a12 = D - E, p ** 2
                a21, a22 = p ** 2, -D - E
                delta = D ** 2 - E ** 2
                denom = p ** 4 + delta
                b11, b12 = (D + E) / denom, (p ** 2) / denom
                b21, b22 = (p ** 2) / denom, (E - D) / denom
                # Check M * B == I_2 identically
                assert a11 * b11 + a12 * b21 == 1
                assert a11 * b12 + a12 * b22 == 0
                assert a21 * b11 + a22 * b21 == 0
                assert a21 * b12 + a22 * b22 == 1
    print("PASS: Exact rational 2x2 resolvent identity M * M^(-1) = I_2 verified.")

    print("\n=== [3] Exact Rational Schur-Complement Splitting Algebra ===")
    for D in [Fraction(1, 2), Fraction(1), Fraction(3, 2)]:
        for M2 in [Fraction(1, 2), Fraction(4, 3), Fraction(2)]:
            for T in [Fraction(1, 25), Fraction(1, 10)]:
                a = D * M2 / 8
                dm_minus_dp = T / M2
                ratio = dm_minus_dp / a
                expected = 8 * T / (D * M2 ** 2)
                assert ratio == expected
    print("PASS: Exact rational Schur-complement constant (T/M_2)/(D M_2/8) = 8T/(D M_2^2) verified.")


if __name__ == "__main__":
    main()
