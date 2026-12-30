#!/usr/bin/env python3
"""Generate publication figures for the 2D biased bilayer graphene quantum dot paper."""
import math
from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from verify_bilayer_dot import (
    K1_exact,
    K3_exact,
    compute_T_and_M,
    radial_bs_eigenvalues,
    solve_bs_log_root,
)

FIG_DIR = Path(__file__).resolve().parent.parent / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update(
    {
        "font.family": "serif",
        "font.size": 10,
        "axes.titlesize": 10.5,
        "axes.labelsize": 10,
        "legend.fontsize": 8.5,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "axes.linewidth": 0.8,
        "lines.linewidth": 1.6,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.08,
    }
)


def make_fig1() -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.1))

    # Panel (a): Bilayer quartic band bottom vs quadratic Dirac dispersion
    p = np.linspace(0.0, 1.8, 400)
    D = 1.0
    E_bi_p = np.sqrt(D ** 2 + p ** 4)
    E_bi_m = -np.sqrt(D ** 2 + p ** 4)
    E_dir_p = np.sqrt(D ** 2 + p ** 2)
    E_dir_m = -np.sqrt(D ** 2 + p ** 2)

    ax1.plot(p, E_bi_p, "-", color="#4c72b0", label=r"Bilayer $\pm\sqrt{D^2 + p^4}$ (quartic edge)")
    ax1.plot(p, E_bi_m, "-", color="#4c72b0")
    ax1.plot(p, E_dir_p, "--", color="#c44e52", label=r"Dirac $\pm\sqrt{D^2 + p^2}$ (quadratic edge)")
    ax1.plot(p, E_dir_m, "--", color="#c44e52")
    ax1.axhspan(-D, D, color="#eef2f7", alpha=0.75, zorder=0, label=r"Spectral gap $(-D, D)$")
    ax1.axhline(D, color="0.5", linestyle=":", linewidth=0.9)
    ax1.axhline(-D, color="0.5", linestyle=":", linewidth=0.9)
    ax1.annotate(
        r"Bound states near $+D$ for $v \to 0^+$",
        xy=(0.25, D - 0.12),
        xytext=(0.55, 0.25),
        fontsize=8.5,
        arrowprops=dict(arrowstyle="->", lw=0.8, color="#2b4c7e"),
    )
    ax1.set_xlabel(r"Radial momentum $p$")
    ax1.set_ylabel(r"Energy $E(p)$ ($D = 1$)")
    ax1.set_title(r"(a) Quartic band edge vs. quadratic Dirac gap")
    ax1.set_xlim(0.0, 1.8)
    ax1.set_ylim(-2.6, 2.8)
    ax1.legend(loc="lower left", frameon=False)
    ax1.grid(True, alpha=0.22)

    # Panel (b): Pointwise ordering 0 <= K_3(r, s) < K_1(r, s) at r = 1.5
    r0 = 1.5
    s = np.linspace(0.001, 3.0, 500)
    k1 = K1_exact(r0, s)
    k3 = K3_exact(r0, s)

    ax2.plot(s, k1, "-", color="#4c72b0", label=r"$K_1(r, s) = \frac{1}{2}\min(r, s)/\max(r, s)$")
    ax2.plot(s, k3, "--", color="#c44e52", label=r"$K_3(r, s) = \mathbf{1}_{s < r}\frac{s}{2r}(1 - s^2/r^2)$")
    ax2.fill_between(s, k3, k1, color="#d9e4f1", alpha=0.65, label=r"$K_1(r,s) - K_3(r,s) > 0$")
    ax2.axvline(r0, color="0.45", linestyle=":", linewidth=1.0)
    ax2.text(r0 + 0.06, 0.06, r"$s = r = 1.5$", fontsize=8.5, color="0.35")
    ax2.set_xlabel(r"Source radius $s$")
    ax2.set_ylabel(r"Hankel kernel value")
    ax2.set_title(r"(b) Off-diagonal Hankel kernels at $r = 1.5$")
    ax2.set_xlim(0.0, 3.0)
    ax2.set_ylim(-0.02, 0.63)
    ax2.legend(loc="upper right", frameon=False)
    ax2.grid(True, alpha=0.22)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_quartic_band_and_kernels.png", dpi=300)
    fig.savefig(FIG_DIR / "fig1_quartic_band_and_kernels.pdf")
    plt.close(fig)


def make_fig2() -> None:
    D = 1.0
    c = 1.0 / (2.0 * D)
    M0, M2, T_val = compute_T_and_M("sech2")
    lim_log = 8.0 / (D * M2)
    pred_split = 8.0 * T_val / (D * M2 ** 2)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.1))

    # Panel (a): Three-state count channels via Birman-Schwinger threshold v_1(eps)
    eps_grid = np.geomspace(1e-10, 1e-3, 15)
    m0_ratio = []
    m_m2, m_p2, m_m3 = [], [], []
    for eps in eps_grid:
        v0 = radial_bs_eigenvalues(0, D, float(eps))[0]
        pred0 = 4.0 * math.sqrt(c * float(eps)) / (math.pi * M0)
        m0_ratio.append(v0 / pred0)
        m_m2.append(radial_bs_eigenvalues(-2, D, float(eps))[0])
        m_p2.append(radial_bs_eigenvalues(+2, D, float(eps))[0])
        m_m3.append(radial_bs_eigenvalues(-3, D, float(eps))[0])

    ax1.semilogx(eps_grid, m0_ratio, "o-", color="#c44e52", markersize=4,
                 label=r"$m=0$: $v_1(\varepsilon)\,\pi M_0 / (4\sqrt{c\varepsilon}) \to 1$")
    ax1.axhline(1.0, color="#c44e52", linestyle=":", linewidth=1.0)
    ax1.semilogx(eps_grid, m_m2, "s--", color="#4c72b0", markersize=3.8,
                 label=r"$m=-2$ (lower order $0$!): $v_1(\varepsilon) \to v_c(-2) > 0$")
    ax1.semilogx(eps_grid, m_p2, "^-.", color="#55a868", markersize=3.8,
                 label=r"$m=+2$: $v_1(\varepsilon) \to v_c(+2) > 0$")
    ax1.semilogx(eps_grid, m_m3, "D:", color="#8172b3", markersize=3.5,
                 label=r"$m=-3$: $v_1(\varepsilon) \to v_c(-3) > 0$")
    ax1.invert_xaxis()
    ax1.set_xlabel(r"Binding energy $\varepsilon = D - E$")
    ax1.set_ylabel(r"Normalized threshold / coupling $v_1(\varepsilon)$")
    ax1.set_title(r"(a) Critical $m=0$ scaling vs. gapped $|m| \geq 2$ ($D=1$)")
    ax1.set_ylim(0.0, 16.5)
    ax1.legend(loc="center left", bbox_to_anchor=(0.02, 0.49), frameon=False, fontsize=8.0)
    ax1.grid(True, which="both", alpha=0.22)

    # Panel (b): Birman-Schwinger log-root convergence of doublet v*ln(eps_-/eps_+)/v^2 -> 8T/(D*M2^2)
    vs = np.array([0.80, 0.65, 0.55, 0.45, 0.35, 0.30, 0.25, 0.20])
    ratios = []
    prod_m, prod_p = [], []
    for v in vs:
        Lm = solve_bs_log_root(-1, D, float(v))
        Lp = solve_bs_log_root(+1, D, float(v))
        ratios.append((Lp - Lm) / float(v))
        prod_m.append(float(v) * Lm)
        prod_p.append(float(v) * Lp)

    ax2.plot(vs, ratios, "o-", color="#4c72b0", markersize=5,
             label=r"$v\ln(\varepsilon_-/\varepsilon_+)/v^2$ (Birman-Schwinger roots)")
    ax2.axhline(pred_split, color="#c44e52", linestyle="--", linewidth=1.3,
                label=rf"Exact limit $8T/(D M_2^2) = {pred_split:.6f}$")
    ax2.set_xlabel(r"Potential depth $v$")
    ax2.set_ylabel(r"Normalized splitting $v\ln(\varepsilon_-/\varepsilon_+)/v^2$")
    ax2.set_title(r"(b) Second-order doublet splitting ($U = \mathrm{sech}^2 r$, $D=1$)")
    ax2.set_xlim(0.16, 0.85)
    ax2.set_ylim(0.145, 0.180)
    ax2.legend(loc="upper left", frameon=False)
    ax2.grid(True, alpha=0.22)

    # Small inset showing common leading logarithmic rate 8/(D*M2)
    ax_ins = ax2.inset_axes([0.50, 0.14, 0.45, 0.38])
    ax_ins.plot(vs, prod_m, "o-", markersize=3, color="#4c72b0", label=r"$m=-1$")
    ax_ins.plot(vs, prod_p, "s--", markersize=3, color="#dd8452", label=r"$m=+1$")
    ax_ins.axhline(lim_log, color="0.3", linestyle=":", linewidth=1.0)
    ax_ins.set_title(rf"Common $v\ln(1/\varepsilon_{{\pm 1}}) \to {lim_log:.3f}$", fontsize=7.5)
    ax_ins.tick_params(labelsize=7)
    ax_ins.spines["top"].set_visible(False)
    ax_ins.spines["right"].set_visible(False)
    ax_ins.legend(loc="upper left", frameon=False, fontsize=7)
    ax_ins.grid(True, alpha=0.2)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_three_state_thresholds.png", dpi=300)
    fig.savefig(FIG_DIR / "fig2_three_state_thresholds.pdf")
    plt.close(fig)


def main() -> None:
    make_fig1()
    make_fig2()
    print("Generated 2 figures (PNG + PDF) in", FIG_DIR)


if __name__ == "__main__":
    main()
