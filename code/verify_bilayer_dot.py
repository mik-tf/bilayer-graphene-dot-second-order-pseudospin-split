#!/usr/bin/env python3
"""Independent pure-NumPy/mpmath verification for the 2D biased bilayer
graphene quantum dot: three-state weak-coupling count, common leading
logarithmic rate, and unconditional signed second-order pseudospin splitting.

Zero SciPy dependency (runs inside the standard 'math' venv).
"""
import math
import time
import numpy as np
import mpmath as mp

mp.mp.dps = 50


def bessel_j_array(m: int, x: np.ndarray) -> np.ndarray:
    """Compute J_m(x) for integer m and 1D/2D array x >= 0 via Miller's backward
    recurrence and small-x power series, accurate to machine precision."""
    sign = 1.0
    n = m
    if n < 0:
        n = -n
        if n % 2 == 1:
            sign = -1.0

    x_arr = np.asarray(x, dtype=np.float64)
    shape = x_arr.shape
    xf = x_arr.ravel()
    out = np.empty_like(xf)

    small = xf < 2.0
    if np.any(small):
        xs = xf[small]
        half_x = 0.5 * xs
        term = (half_x ** n) / math.factorial(n)
        acc = term.copy()
        neg_hx2 = -(half_x * half_x)
        for k in range(1, 22):
            term = term * (neg_hx2 / (k * (n + k)))
            acc = acc + term
            if np.max(np.abs(term)) < 1e-18:
                break
        out[small] = sign * acc

    rest = ~small
    if np.any(rest):
        xr_all = xf[rest]
        out_rest = np.empty_like(xr_all)
        bins = [(2.0, 12.0), (12.0, 40.0), (40.0, 120.0), (120.0, float("inf"))]
        for lo, hi in bins:
            bm = (xr_all >= lo) & (xr_all < hi)
            if not np.any(bm):
                continue
            xr = xr_all[bm]
            x_max = float(np.max(xr))
            K = max(n + 40, int(1.5 * x_max) + 45)
            if K % 2 == 1:
                K += 1
            j_curr = np.full_like(xr, 1e-200)
            j_next = np.zeros_like(xr)
            norm = np.zeros_like(xr)
            j_target = np.zeros_like(xr)
            if n == K:
                j_target = j_curr.copy()

            inv_x = 1.0 / xr
            for k in range(K, 0, -1):
                j_prev = (2.0 * k) * inv_x * j_curr - j_next
                big = np.abs(j_prev) > 1e100
                if np.any(big):
                    j_prev[big] *= 1e-100
                    j_curr[big] *= 1e-100
                    norm[big] *= 1e-100
                    j_target[big] *= 1e-100
                if (k - 1) == 0:
                    norm += j_prev
                elif (k - 1) % 2 == 0:
                    norm += 2.0 * j_prev
                if (k - 1) == n:
                    j_target = j_prev.copy()
                j_next = j_curr
                j_curr = j_prev

            out_rest[bm] = sign * (j_target / norm)
        out[rest] = out_rest

    return out.reshape(shape)


def K1_exact(r: np.ndarray, s: np.ndarray) -> np.ndarray:
    return 0.5 * np.minimum(r, s) / np.maximum(r, s)


def K3_exact(r: np.ndarray, s: np.ndarray) -> np.ndarray:
    out = np.zeros(np.broadcast_shapes(np.shape(r), np.shape(s)), dtype=np.float64)
    rb, sb = np.broadcast_arrays(np.asarray(r, dtype=np.float64), np.asarray(s, dtype=np.float64))
    mask = sb < rb
    out[mask] = (sb[mask] / (2.0 * rb[mask])) * (1.0 - (sb[mask] / rb[mask]) ** 2)
    return out


def verify_bessel_vs_mpmath() -> None:
    print("=== [1] Pure-NumPy Bessel J_m Cross-Check vs mpmath (dps=50) ===")
    test_x = np.array([1e-10, 1e-4, 0.25, 1.5, 7.0, 25.0, 60.0])
    max_err = 0.0
    for m in [-4, -3, -2, -1, 0, 1, 2, 3, 4]:
        vals = bessel_j_array(m, test_x)
        for xi, vi in zip(test_x, vals):
            ref = float(mp.besselj(m, mp.mpf(float(xi))))
            err = abs(vi - ref)
            max_err = max(max_err, err)
            assert err < 1e-13, f"Bessel mismatch m={m}, x={xi}: {vi} vs {ref}"
    print(f"PASS: Bessel J_m across m in [-4..4], x in [1e-10..60]: max_abs_err = {max_err:.3e}")


def verify_hankel_kernels_and_moments() -> None:
    print("\n=== [2] Hankel Kernels K1, K3, 50-Digit Moments & Splitting Constant ===")
    # Verify K3(r,s) = (4/r^3) int_0^r t^2 K1(t,s) dt - K1(r,s) at 50 digits via mpmath
    def mp_K1(t, s):
        return mp.mpf("0.5") * min(t, s) / max(t, s)

    def mp_K3(r, s):
        return (s / (2 * r)) * (1 - (s / r) ** 2) if s < r else mp.mpf(0)

    for rv, sv in [(mp.mpf("1.5"), mp.mpf("0.7")), (mp.mpf("0.7"), mp.mpf("1.5")),
                   (mp.mpf("2.0"), mp.mpf("2.0")), (mp.mpf("3.1"), mp.mpf("1.2"))]:
        if sv < rv:
            integral = mp.quad(lambda t: t ** 2 * mp_K1(t, sv), [0, sv, rv])
        else:
            integral = mp.quad(lambda t: t ** 2 * mp_K1(t, sv), [0, rv])
        lhs = (4 / rv ** 3) * integral - mp_K1(rv, sv)
        rhs = mp_K3(rv, sv)
        assert abs(lhs - rhs) < mp.mpf("1e-45"), f"Kernel identity mismatch at ({rv},{sv})"
        assert mp.mpf(0) <= rhs < mp_K1(rv, sv)
    print("PASS: 50-digit quadrature verifies K3 = (4/r^3) int_0^r t^2 K1 dt - K1 and 0 <= K3 < K1.")

    # Direct numerical Hankel Bessel integral check int_0^inf J_m(pr) J_1(ps) dp/p
    x1, w1 = np.polynomial.legendre.leggauss(260)
    p1 = 2.5 * (x1 + 1.0)
    dp1 = 2.5 * w1
    x2, w2 = np.polynomial.legendre.leggauss(260)
    p2 = 5.0 + 47.5 * (x2 + 1.0)
    dp2 = 47.5 * w2
    p_int = np.concatenate([p1, p2])
    dp_int = np.concatenate([dp1, dp2])

    for r_val, s_val in [(1.5, 0.7), (0.7, 1.5), (2.0, 2.0)]:
        j1r = bessel_j_array(1, p_int * r_val)
        j3r = bessel_j_array(3, p_int * r_val)
        j1s = bessel_j_array(1, p_int * s_val)
        k1_num = float(np.sum(dp_int * j1r * j1s / p_int))
        k3_num = float(np.sum(dp_int * j3r * j1s / p_int))
        k1_ex = float(K1_exact(r_val, s_val))
        k3_ex = float(K3_exact(r_val, s_val))
        assert abs(k1_num - k1_ex) < 3e-3
        assert abs(k3_num - k3_ex) < 3e-3
        print(f"  Hankel check (r={r_val}, s={s_val}): K1 num={k1_num:.6f} (ex={k1_ex:.6f}) | K3 num={k3_num:.6f} (ex={k3_ex:.6f})")

    # Grid check 0 <= K3 < K1
    grid = np.linspace(0.05, 20.0, 120)
    rr, ss = np.meshgrid(grid, grid, indexing="ij")
    k1_g = K1_exact(rr, ss)
    k3_g = K3_exact(rr, ss)
    assert np.all(k3_g >= 0.0) and np.all(k3_g < k1_g)
    print(f"PASS: Pointwise grid check 0 <= K3 < K1 on 120x120 grid, min(K1 - K3) = {np.min(k1_g - k3_g):.6e}")

    # 50-digit moments for U(r) = sech^2(r)
    M0 = mp.quad(lambda r: r / mp.cosh(r) ** 2, [0, mp.inf])
    M2 = mp.quad(lambda r: (r ** 3) / mp.cosh(r) ** 2, [0, mp.inf])
    M4 = mp.quad(lambda r: (r ** 5) / mp.cosh(r) ** 2, [0, mp.inf])
    M0_exact = mp.log(2)
    M2_exact = mp.mpf(9) / 8 * mp.zeta(3)
    M4_exact = mp.mpf(225) / 32 * mp.zeta(5)
    assert abs(M0 - M0_exact) < mp.mpf("1e-45")
    assert abs(M2 - M2_exact) < mp.mpf("1e-45")
    assert abs(M4 - M4_exact) < mp.mpf("1e-44")
    print(f"Moments (sech^2 r): M0={mp.nstr(M0, 16)} (ln 2), M2={mp.nstr(M2, 16)} (9/8 zeta(3)), M4={mp.nstr(M4, 16)}")

    # High-accuracy T and 8*T/(D*M2^2) for sech^2(r) and exp(-r^2)
    for name, u_fn, Rmax in [
        ("sech^2(r)", lambda r: 1.0 / np.cosh(r) ** 2, 18.0),
        ("exp(-r^2)", lambda r: np.exp(-(r ** 2)), 7.5),
    ]:
        xr, wr = np.polynomial.legendre.leggauss(220)
        rg = 0.5 * Rmax * (xr + 1.0)
        drg = 0.5 * Rmax * wr
        Ug = u_fn(rg)
        M0_n = float(np.sum(rg * drg * Ug))
        M2_n = float(np.sum((rg ** 3) * drg * Ug))
        F1 = np.zeros_like(rg)
        F3 = np.zeros_like(rg)
        for idx, rv in enumerate(rg):
            s_in = 0.5 * rv * (xr + 1.0)
            ds_in = 0.5 * rv * wr
            U_in = u_fn(s_in)
            s_out = rv + 0.5 * (Rmax - rv) * (xr + 1.0)
            ds_out = 0.5 * (Rmax - rv) * wr
            U_out = u_fn(s_out)
            F1[idx] = float(
                np.sum(ds_in * (s_in / (2.0 * rv)) * (s_in ** 2) * U_in)
                + np.sum(ds_out * (rv / (2.0 * s_out)) * (s_out ** 2) * U_out)
            )
            F3[idx] = float(
                np.sum(ds_in * (s_in / (2.0 * rv)) * (1.0 - (s_in / rv) ** 2) * (s_in ** 2) * U_in)
            )
        assert np.all(F3 >= 0.0) and np.all(F3 < F1)
        T_val = float(np.sum(rg * drg * Ug * (F1 ** 2 - F3 ** 2)))
        coef_D1 = 8.0 * T_val / (1.0 * M2_n ** 2)
        print(f"  {name:10s}: M0={M0_n:.10f}, M2={M2_n:.10f}, T={T_val:.10f}, 8T/(D*M2^2)|_(D=1) = {coef_D1:.8f}")
        if name == "sech^2(r)":
            assert abs(T_val - 0.0350266666) < 1e-8
            assert abs(coef_D1 - 0.15322643) < 1e-6


def compute_T_and_M(potential: str = "sech2") -> tuple[float, float, float]:
    u_fn = (lambda r: 1.0 / np.cosh(r) ** 2) if potential == "sech2" else (lambda r: np.exp(-(r ** 2)))
    Rmax = 18.0 if potential == "sech2" else 7.5
    xr, wr = np.polynomial.legendre.leggauss(200)
    rg = 0.5 * Rmax * (xr + 1.0)
    drg = 0.5 * Rmax * wr
    Ug = u_fn(rg)
    M0 = float(np.sum(rg * drg * Ug))
    M2 = float(np.sum((rg ** 3) * drg * Ug))
    F1 = np.zeros_like(rg)
    F3 = np.zeros_like(rg)
    for idx, rv in enumerate(rg):
        s_in = 0.5 * rv * (xr + 1.0)
        ds_in = 0.5 * rv * wr
        U_in = u_fn(s_in)
        s_out = rv + 0.5 * (Rmax - rv) * (xr + 1.0)
        ds_out = 0.5 * (Rmax - rv) * wr
        U_out = u_fn(s_out)
        F1[idx] = float(
            np.sum(ds_in * (s_in / (2.0 * rv)) * (s_in ** 2) * U_in)
            + np.sum(ds_out * (rv / (2.0 * s_out)) * (s_out ** 2) * U_out)
        )
        F3[idx] = float(
            np.sum(ds_in * (s_in / (2.0 * rv)) * (1.0 - (s_in / rv) ** 2) * (s_in ** 2) * U_in)
        )
    T_val = float(np.sum(rg * drg * Ug * (F1 ** 2 - F3 ** 2)))
    return M0, M2, T_val


def radial_bs_eigenvalues(
    m: int,
    D: float,
    eps: float,
    potential: str = "sech2",
    N_r: int = 84,
    N_k: int = 240,
) -> np.ndarray:
    """Compute top positive eigenvalues of the radial Birman-Schwinger operator K_m(D - eps),
    returning critical couplings v_k = 1 / mu_k(K_m) sorted ascending."""
    xi, wi = np.polynomial.legendre.leggauss(N_r)
    if potential == "sech2":
        Rmax = 14.0
        r = 0.5 * Rmax * (xi + 1.0)
        dr = 0.5 * Rmax * wi
        w_r = 1.0 / np.cosh(r)
    elif potential == "gauss":
        Rmax = 6.5
        r = 0.5 * Rmax * (xi + 1.0)
        dr = 0.5 * Rmax * wi
        w_r = np.exp(-0.5 * r * r)
    else:
        raise ValueError(potential)

    delta = eps * (2.0 * D - eps)
    knots = [0.0, 1e-6, 1e-5, 1e-4, 1e-3, 5e-3, 0.02, 0.08, 0.25, 0.7, 2.0, 8.0, 18.0]
    ks, dks = [], []
    per = max(16, N_k // (len(knots) - 1))
    xk, wk = np.polynomial.legendre.leggauss(per)
    for a, b in zip(knots[:-1], knots[1:]):
        ks.append(0.5 * (b - a) * xk + 0.5 * (a + b))
        dks.append(0.5 * (b - a) * wk)
    k = np.concatenate(ks)
    dk = np.concatenate(dks)

    kr = np.outer(k, r)
    weight_r = w_r * np.sqrt(r * dr)
    weight_k = np.sqrt(k * dk)
    Um = bessel_j_array(abs(m), kr) * weight_r[None, :] * weight_k[:, None]
    Um2 = bessel_j_array(abs(m + 2), kr) * weight_r[None, :] * weight_k[:, None]

    denom = k ** 4 + delta
    d11 = (2.0 * D - eps) / denom
    d12 = (k ** 2) / denom
    d22 = (-eps) / denom

    K11 = (Um.T * d11) @ Um
    K12 = (Um.T * d12) @ Um2
    K22 = (Um2.T * d22) @ Um2
    K = np.block([[K11, K12], [K12.T, K22]])
    ev = np.linalg.eigvalsh(K)[::-1]
    pos = ev[ev > 1e-12]
    return 1.0 / pos[:4]


def solve_bs_log_root(
    m: int,
    D: float,
    v: float,
    potential: str = "sech2",
    N_r: int = 100,
    N_k: int = 280,
) -> float:
    """Solve v * mu_1(K_m(D - exp(-L))) = 1 for L = ln(1/eps_m) via bisection.
    Avoids near-threshold matrix conditioning loss at very small binding energies."""
    lo, hi = 0.0, 60.0
    for _ in range(52):
        mid = 0.5 * (lo + hi)
        eps = math.exp(-mid)
        v1 = radial_bs_eigenvalues(m, D, eps, potential=potential, N_r=N_r, N_k=N_k)[0]
        if v1 > v:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def bilayer_shifted_eps(
    m: int,
    D: float,
    v: float,
    potential: str = "sech2",
    N_p: int = 180,
    N_r: int = 200,
) -> float:
    """Compute binding energy eps = D - E_1(v) directly from the shifted
    momentum-space Hamiltonian (H - D*I) psi = (-eps) psi."""
    xr, wr = np.polynomial.legendre.leggauss(N_r)
    Rmax = 18.0 if potential == "sech2" else 7.5
    rg = 0.5 * Rmax * (xr + 1.0)
    drg = 0.5 * Rmax * wr
    Ug = (1.0 / np.cosh(rg) ** 2) if potential == "sech2" else np.exp(-(rg ** 2))

    xs, ws = np.polynomial.legendre.leggauss(N_p)
    sg = 0.5 * (xs + 1.0)
    ds = 0.5 * ws
    Pmax = 10.0
    a_map = 14.0
    p = Pmax * (np.exp(a_map * sg) - 1.0) / (np.exp(a_map) - 1.0)
    dp = Pmax * a_map * np.exp(a_map * sg) / (np.exp(a_map) - 1.0) * ds
    w_sqrt = np.sqrt(p * dp)

    Jm = bessel_j_array(abs(m), np.outer(p, rg))
    Jm2 = bessel_j_array(abs(m + 2), np.outer(p, rg))
    rwU = rg * drg * Ug
    Km = (Jm * rwU) @ Jm.T * np.outer(w_sqrt, w_sqrt)
    Km2 = (Jm2 * rwU) @ Jm2.T * np.outer(w_sqrt, w_sqrt)

    Hs = np.zeros((2 * N_p, 2 * N_p))
    Hs[:N_p, :N_p] = -v * Km
    Hs[N_p:, N_p:] = np.diag(np.full(N_p, -2.0 * D)) - v * Km2
    Hs[:N_p, N_p:] = np.diag(p ** 2)
    Hs[N_p:, :N_p] = np.diag(p ** 2)
    ev = np.linalg.eigvalsh(Hs)
    gap = ev[(ev > -2.0 * D + 0.1) & (ev < -1e-13)]
    return float(-gap[0]) if len(gap) else float("nan")


def verify_three_state_and_doublet() -> None:
    print("\n=== [3] Three-State Weak-Coupling Count & Leading Rates (D = 1.0, sech^2 r) ===")
    D = 1.0
    c = 1.0 / (2.0 * D)
    M0, M2, T_val = compute_T_and_M("sech2")
    lim_log = 8.0 / (D * M2)

    print("Channel m = 0 (algebraic): v_1(eps) * pi*M0 / (4*sqrt(c*eps)) -> 1")
    for eps in [1e-4, 1e-6, 1e-8, 1e-10]:
        vs = radial_bs_eigenvalues(0, D, eps)
        pred = 4.0 * math.sqrt(c * eps) / (math.pi * M0)
        print(f"  eps={eps:.0e}: v1={vs[0]:.9f}, pred={pred:.9f}, v1/pred={vs[0]/pred:.6f}, v2={vs[1]:.5f}")
    assert abs(vs[0] / pred - 1.0) < 5e-4 and vs[1] > 2.0

    print("\nDoublet m = -1 vs m = +1 (common leading rate 8/(D*M2), v_2 > 2):")
    for eps in [1e-5, 1e-7, 1e-9, 1e-11]:
        vm = radial_bs_eigenvalues(-1, D, eps)
        vp = radial_bs_eigenvalues(+1, D, eps)
        ln_e = math.log(1.0 / eps)
        print(
            f"  eps={eps:.0e}: m=-1 v1*ln={vm[0]*ln_e:.6f} (v2={vm[1]:.4f}) | "
            f"m=+1 v1*ln={vp[0]*ln_e:.6f} (v2={vp[1]:.4f}) | target={lim_log:.6f}"
        )
    assert vm[0] < vp[0]  # at fixed eps, m=-1 requires smaller coupling => deeper bound at fixed v
    assert vm[1] > 5.0 and vp[1] > 5.0

    print("\nHigher channels |m| >= 2 at eps = 1e-8 (including m = -2 with lower spinor order 0!):")
    for m in [-4, -3, -2, 2, 3, 4]:
        vs = radial_bs_eigenvalues(m, D, 1e-8)
        print(f"  m={m:2d} (upper |m|={abs(m)}, lower |m+2|={abs(m+2)}): v_1(1e-8) = {vs[0]:.6f}")
        assert vs[0] > 3.5

    print("\n=== [4] Birman-Schwinger Log-Root Second-Order Splitting v*ln(eps_-/eps_+)/v^2 -> 8T/(D*M2^2) ===")
    pred_split = 8.0 * T_val / (D * M2 ** 2)
    errs = []
    for v in [0.80, 0.60, 0.45, 0.35, 0.30, 0.25, 0.20]:
        Lm = solve_bs_log_root(-1, D, v)
        Lp = solve_bs_log_root(+1, D, v)
        em = math.exp(-Lm)
        ep = math.exp(-Lp)
        ratio = (Lp - Lm) / v
        errs.append(abs(ratio - pred_split))
        print(
            f"  v={v:4.2f}: eps(-1)={em:.5e}, eps(+1)={ep:.5e}, "
            f"v*L_-={v*Lm:.6f}, v*L_+={v*Lp:.6f}, ratio={ratio:.6f} (limit={pred_split:.6f})"
        )
        assert Lm < Lp
        if v >= 0.35:
            em_s = bilayer_shifted_eps(-1, D, v)
            ep_s = bilayer_shifted_eps(+1, D, v)
            assert abs(em_s - em) / em < 5e-3 and abs(ep_s - ep) / ep < 5e-3
    assert errs[-1] < errs[0] and abs(ratio - pred_split) < 0.006

    # Also verify Gaussian U(r) = exp(-r^2) and D = 0.5 scaling
    M0_g, M2_g, T_g = compute_T_and_M("gauss")
    pred_g = 8.0 * T_g / (1.0 * M2_g ** 2)
    Lm_g = solve_bs_log_root(-1, 1.0, 1.15, potential="gauss")
    Lp_g = solve_bs_log_root(+1, 1.0, 1.15, potential="gauss")
    ratio_g = (Lp_g - Lm_g) / 1.15
    print(f"\nGaussian U(r)=exp(-r^2), D=1, v=1.15: L_-={Lm_g:.5f}, L_+={Lp_g:.5f}, ratio={ratio_g:.6f} vs asymp limit={pred_g:.6f}")
    assert Lm_g < Lp_g and abs(ratio_g - pred_g) < 0.08

    pred_Dhalf = 8.0 * T_val / (0.5 * M2 ** 2)
    Lm_d = solve_bs_log_root(-1, 0.5, 0.70, potential="sech2")
    Lp_d = solve_bs_log_root(+1, 0.5, 0.70, potential="sech2")
    ratio_d = (Lp_d - Lm_d) / 0.70
    print(f"D-scaling check (sech^2 r, D=0.5, v=0.70): L_-={Lm_d:.5f}, L_+={Lp_d:.5f}, ratio={ratio_d:.6f} vs asymp limit={pred_Dhalf:.6f}")
    assert Lm_d < Lp_d and abs(ratio_d - pred_Dhalf) < 0.08


def main() -> None:
    verify_bessel_vs_mpmath()
    verify_hankel_kernels_and_moments()
    verify_three_state_and_doublet()
    print("\nALL VERIFICATION CHECKS PASSED")


if __name__ == "__main__":
    main()
