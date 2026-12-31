---
title: "A hidden second-order split in biased bilayer graphene quantum dots"
description: "A plain-language introduction to why a shallow radial dip in biased bilayer graphene traps three weak bound states without parameter tuning, and why a second-order Hankel kernel difference splits the logarithmic doublet."
author: "Michaël Perreault"
date: "2026-12-31"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    ```
header_title: "Second-order split in bilayer graphene dots"
---

**Abstract.** Apply an electric bias across two stacked sheets of graphene and etch a shallow circular well. Unlike ordinary quadratic-band semiconductors, biased bilayer graphene naturally has a quartic energy edge $E(p) = \pm\sqrt{D^2 + p^4}$ for every bias $D > 0$, without fine-tuning any coupling constant. As a result, a weak attractive well always traps **exactly three** gap bound states near the upper edge $+D$ (one algebraic state and a logarithmic doublet), while every higher angular channel remains unbound until a positive threshold depth. Even more remarkably, both states of the doublet share the exact same leading logarithmic rate, yet a second-order off-diagonal pseudospin term breaks the tie unconditionally in favor of the $m = -1$ state. It accompanies the research paper that contains the complete mathematical proofs.

**Keywords.** bilayer graphene; quantum dot; quartic dispersion; Birman-Schwinger operator; pseudospin splitting.

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25840087](https://doi.org/10.5281/zenodo.25840087). This text is licensed under CC BY 4.0.*

# A natural quartic band edge {#sec.quartic}

In monolayer graphene, low-energy electrons behave like relativistic Dirac fermions whose energy grows linearly with momentum $p$, or hyperbolically as $\pm\sqrt{D^2 + p^2}$ when a gap $2D$ opens. In Bernal-stacked bilayer graphene, interlayer hopping turns that linear coupling into a quadratic chiral coupling $p^2 e^{\pm 2i\theta_p}$ between the two sublattice layers (pseudospin). Adding a perpendicular interlayer bias $D > 0$ produces the effective two-band Hamiltonian
$$H(v) = \sigma_x(\partial_x^2 - \partial_y^2) + 2\sigma_y\partial_x\partial_y + D\sigma_z - v U(r) I_2,$$
for a single valley and spin, where $U(r) \ge 0$ is a bounded, decaying circular well of depth $v > 0$.

Without any potential ($v = 0$), the free energy spectrum splits into two symmetric bands $\pm\sqrt{D^2 + p^4}$, leaving a clean spectral gap $(-D, D)$. Near $p = 0$, the upper band edge behaves like
$$\sqrt{D^2 + p^4} = D + \frac{p^4}{2D} + O(p^8),$$
which is quartic rather than quadratic for **every** $D > 0$, with no need to tune parameters to a critical point.

![Quartic bilayer dispersion against the quadratic Dirac gap (left) and pointwise ordering of the off-diagonal Hankel kernels $K_1(r, s) > K_3(r, s) \ge 0$ at $r = 1.5$ (right).](../figures/fig1_quartic_band_and_kernels.png){width=88%}

<!-- audio-description
Figure 1 has two panels. Left panel (a) compares the bilayer graphene bands plus or minus sqrt(D^2 + p^4) (solid blue) with Dirac bands plus or minus sqrt(D^2 + p^2) (dashed red) for D = 1, highlighting the flat quartic edge near +D and the spectral gap (-1, 1). Right panel (b) plots the off-diagonal Hankel kernels K_1(1.5, s) (solid blue) and K_3(1.5, s) (dashed red) against radius s from 0 to 3, showing K_1 strictly above K_3 everywhere with shaded positive difference and K_3 dropping to zero for s >= 1.5.
-->

These two curves encode both steps of the mechanism: the flat quartic edge in panel (a) amplifies small-momentum states enough to overcome the two-dimensional threshold barrier, while the strict gap $K_1 > K_3$ in panel (b) breaks the symmetry between opposing angular pseudospins.

# Three bound states near the upper edge {#sec.three}

Because the well $-v U(r) I_2$ is attractive, it pulls eigenvalues down from the upper continuum $[D, \infty)$ into the gap $(-D, D)$ at energies $E_m = D - \varepsilon_m$ ($\varepsilon_m > 0$), while the lower band stays away at weak coupling. Decomposing by angular momentum $m \in \mathbb{Z}$, the upper pseudospin component carries Bessel order $|m|$ and the lower component carries order $|m+2|$.

At small momentum $p$, the upper component dominates near $+D$, dividing all angular channels into three classes:

- **The central channel ($m = 0$).** Here $J_0(pr) \approx 1$ meets the quartic denominator $p^4/(2D) + \varepsilon$, giving an algebraic bound state with $\sqrt{\varepsilon_0}/v \to \pi M_0 / (4\sqrt{c})$, where $c = 1/(2D)$ and $M_0 = \int_0^\infty r U(r)\,dr$.
- **The logarithmic doublet ($m = \pm 1$).** Both $m = -1$ and $m = +1$ have upper Bessel order $|m| = 1$ ($J_1(pr) \sim pr/2$), so both share the exact same leading logarithmic rate $v \ln(1/\varepsilon_{\pm 1}) \to 8/(D M_2)$, where $M_2 = \int_0^\infty r^3 U(r)\,dr$.
- **All higher channels ($|m| \ge 2$).** Every higher channel has upper Bessel order $|m| \ge 2$ ($J_m(pr) = O(p^2)$), which tames the $p^4$ denominator into a bounded integral. Crucially, this includes $m = -2$: even though its lower pseudospin component has order $m + 2 = 0$ ($J_0$), near $+D$ the lower-band coupling is suppressed by $p^2/(2D)$ and cannot create a weak-coupling bound state.

Orthogonal-complement compression inside $m \in \{-1, 0, +1\}$ rules out any second bound state at small $v$, leaving **exactly three** bound states for all sufficiently small $v > 0$.

# How the second-order pseudospin split decides the winner {#sec.split}

Because $m = -1$ and $m = +1$ have the same leading logarithmic rate $8/(D M_2)$, deciding which state binds more deeply requires going to **second order** in the Birman-Schwinger operator. Projecting onto the rank-one leading mode $e = (r\sqrt{U}, 0)^T / \sqrt{M_2}$ and applying Schur complementation to the orthogonal remainder $Q = I - e e^*$ reveals that the difference between $m = -1$ and $m = +1$ enters solely through the lower pseudospin component of $R_m e$.

There, $m = -1$ carries lower angular order $|-1 + 2| = 1$, giving the radial Green kernel $K_1(r, s) = \frac{1}{2}\min(r, s)/\max(r, s)$, whereas $m = +1$ carries lower order $|1 + 2| = 3$, giving $K_3(r, s) = \mathbf{1}_{s < r}\frac{s}{2r}(1 - s^2/r^2)$. As Figure 1(b) illustrates, $0 \le K_3(r, s) < K_1(r, s)$ at every positive $(r, s)$, forcing the weighted splitting integral $T = \int_0^\infty r U(r)(F_1(r)^2 - F_3(r)^2)\,dr$ to be strictly positive. Consequently,
$$\begin{aligned}
v \ln\left(\frac{\varepsilon_-}{\varepsilon_+}\right) &= \frac{8 T}{D M_2^2} v^2 + o(v^2) \qquad (v \to 0^+), \\
F_j(r) &:= \int_0^\infty K_j(r, s)\, s^2 U(s)\,ds \quad (j \in \{1, 3\}),
\end{aligned}$$
proving unconditionally that $m = -1$ is strictly more deeply bound than $m = +1$ (Theorems 1.1 to 1.3 of the research paper). Figure 2 confirms both the three-state channel count and the second-order splitting convergence for $U(r) = \mathrm{sech}^2 r$, $D = 1$.

![Weak-coupling thresholds in $m=0$ and $|m| \ge 2$ (left) and convergence of the second-order doublet splitting $v \ln(\varepsilon_-/\varepsilon_+)/v^2$ toward $8T/(D M_2^2) = 0.153226$ for $U(r) = \mathrm{sech}^2 r$, $D = 1$ (right).](../figures/fig2_three_state_thresholds.png){width=88%}

<!-- audio-description
Figure 2 has two panels for U(r) = sech^2(r) and D = 1. Left panel (a) plots the Birman-Schwinger threshold coupling v_1(epsilon) against binding energy epsilon on a reversed log scale: m = 0 normalized ratio converges to 1.0 (red), while m = -2 (blue), m = +2 (green), and m = -3 (purple) remain bounded above positive thresholds. Right panel (b) plots v ln(eps_- / eps_+)/v^2 against depth v from 0.80 down to 0.20, converging smoothly toward the dashed horizontal limit 0.153226, with an inset showing both m = -1 and m = +1 approaching their common leading rate 5.916.
-->

As panel (a) makes visible, even the exceptional channel $m = -2$ stops above a positive threshold ($v_1(10^{-8}) = 4.750340$), while panel (b) tracks the splitting ratio smoothly down to the weak-coupling asymptote $0.153226$.

# Scope {#sec.scope}

The three-state count, common leading logarithmic rate, and signed second-order splitting (Theorems 1.1 to 1.3) apply to the chiral two-band biased bilayer graphene Hamiltonian for every $D > 0$, single valley and spin, and nonzero bounded nonnegative radial wells $U \ge 0$ satisfying the sixth-moment decay condition $\int_0^\infty (1 + r^6) U(r) r\,dr < \infty$ (with moments $M_j = \int_0^\infty r^{j+1} U(r)\,dr$) in the weak-coupling regime $v \to 0^+$. Higher thresholds, non-radial or sign-indefinite wells, and four-band Mexican-hat corrections lie outside this scope.

# Verification {#sec.verify}

The full Bessel transforms, operator-theoretic proofs, operator expansion, and Schur-complement derivation appear in the research paper. Lean 4 on Mathlib (`lean/BilayerDot/Core.lean`, matched against `lean/Challenge.lean` with zero `sorry` and standard axioms only) formalizes the polynomial Hankel identities from explicit $K_1$, weighted positivity assuming continuity and integrability of $U$, the conditional second-order asymptotic subtraction assuming (4.3) and $d_- > d_+$, and an abstract inner-product compression inequality, alongside independent pure-NumPy/mpmath and SymPy verification (`code/`).

# Concluding remarks {#sec.conclusion}

Biased bilayer graphene turns the fragile two-dimensional weak-coupling threshold into an exact three-state spectrum without parameter tuning, and uses an off-diagonal Hankel kernel gap $K_1 > K_3$ to separate its degenerate doublet cleanly at second order.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to E. McCann and V. I. Fal'ko, whose chiral effective Hamiltonian for biased bilayer graphene in *Landau-level degeneracy and quantum Hall effect in a graphite bilayer* [MF06], and F. Ferrulli, A. Laptev, and O. Safronov, whose spectral analysis in *Eigenvalues of the bilayer graphene operator with a complex valued potential* [FLS16], provided the physical and operator-theoretic foundation built on here.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

*Signed Second-Order Pseudospin Logarithmic Splitting in a 2D Biased Bilayer Graphene Quantum Dot*, Michaël Perreault. Research paper, version 1.0, 2026-12-30 (in the same archive as this text). It contains the full proofs, the Lean 4 formalization, and the numerical verification scripts.

# References {#sec.refs .unnumbered}

- **[FLS16]** F. Ferrulli, A. Laptev, O. Safronov, *Eigenvalues of the bilayer graphene operator with a complex valued potential*, Analysis and Mathematical Physics **9** (2019), arXiv:1612.05304.
- **[MF06]** E. McCann, V. I. Fal'ko, *Landau-level degeneracy and quantum Hall effect in a graphite bilayer*, Phys. Rev. Lett. **96** (2006), 086805, doi:10.1103/PhysRevLett.96.086805, arXiv:cond-mat/0510237.
