#!/usr/bin/env python3
"""Symbolic SymPy verification of the off-diagonal Hankel kernel identity
K_3(r, s) = (4/r^3) int_0^r t^2 K_1(t, s) dt - K_1(r, s)
and the Birman-Schwinger resolvent matrix identity for the 2D biased
bilayer graphene Hamiltonian.
"""
import sympy as sp


def main() -> None:
    print("=== [1] Symbolic Hankel Kernel Identity K_3 from K_1 ===")
    r, s, t = sp.symbols("r s t", positive=True)

    # Outer regime: 0 < s < r
    # K_1(t, s) = t/(2s) on [0, s], s/(2t) on [s, r]
    I_outer = sp.integrate(t ** 2 * (t / (2 * s)), (t, 0, s)) + sp.integrate(
        t ** 2 * (s / (2 * t)), (t, s, r)
    )
    K3_outer = sp.simplify(4 / r ** 3 * I_outer - s / (2 * r))
    K3_expected_outer = s / (2 * r) * (1 - (s / r) ** 2)
    assert sp.simplify(K3_outer - K3_expected_outer) == 0
    print(f"PASS outer (0 < s < r): I_outer = {sp.factor(I_outer)}, K3 = {sp.factor(K3_outer)}")

    # Inner regime: 0 < r <= s
    # K_1(t, s) = t/(2s) on [0, r]
    I_inner = sp.integrate(t ** 2 * (t / (2 * s)), (t, 0, r))
    K3_inner = sp.simplify(4 / r ** 3 * I_inner - r / (2 * s))
    assert K3_inner == 0
    print(f"PASS inner (0 < r <= s): I_inner = {sp.factor(I_inner)}, K3 = {K3_inner}")

    print("\n=== [2] Symbolic 2x2 Free Resolvent Identity (H_0(p) - E)^(-1) ===")
    p, D, E, eps = sp.symbols("p D E eps", positive=True)
    H0 = sp.Matrix([[D, p ** 2], [p ** 2, -D]])
    res = sp.simplify((H0 - E * sp.eye(2)).inv())
    delta = D ** 2 - E ** 2
    res_expected = sp.Matrix([[D + E, p ** 2], [p ** 2, E - D]]) / (p ** 4 + delta)
    assert sp.simplify(res - res_expected) == sp.zeros(2, 2)
    print("PASS: (H_0(p) - E)^(-1) = [[D+E, p^2], [p^2, E-D]] / (p^4 + D^2 - E^2)")

    res_eps = sp.simplify(res.subs(E, D - eps))
    print(f"At E = D - eps: resolvent denominator = {sp.factor(sp.fraction(res_eps[0, 0])[1])}")

    print("\n=== [3] Symbolic Schur-Complement Splitting Algebra ===")
    a, b, dm, dp, v = sp.symbols("a b d_m d_p v", positive=True)
    Lm = (1 - b * v - dm * v ** 2) / (a * v)
    Lp = (1 - b * v - dp * v ** 2) / (a * v)
    split_expr = sp.simplify(v * (Lp - Lm) / v ** 2)
    assert sp.simplify(split_expr - (dm - dp) / a) == 0

    T_sym, M2_sym = sp.symbols("T M_2", positive=True)
    final_coef = sp.simplify(((T_sym / M2_sym) / (D * M2_sym / 8)))
    assert sp.simplify(final_coef - 8 * T_sym / (D * M2_sym ** 2)) == 0
    print(f"PASS: v*(L_+ - L_-)/v^2 = {split_expr}, and (T/M_2)/(D*M_2/8) = {final_coef}")


if __name__ == "__main__":
    main()
