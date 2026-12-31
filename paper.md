---
title: "Signed Second-Order Pseudospin Logarithmic Splitting in a 2D Biased Bilayer Graphene Quantum Dot"
author: "Michaël Perreault"
description: "We prove an exact three-state weak-coupling count near +D, a common leading logarithmic rate 8/(D M_2) for m = +-1, and an unconditional signed second-order pseudospin splitting v ln(eps_-/eps_+) = (8 T/(D M_2^2)) v^2 + o(v^2) (T strictly positive via off-diagonal Hankel kernels K_3 below K_1) for a 2D biased bilayer graphene quantum dot."
date: "2026-12-31"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Biased bilayer graphene quantum dot"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    \usepackage{needspace}
    \numberwithin{theorem}{section}\numberwithin{lemma}{section}
    \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem}\makeatother
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We determine the weak-coupling discrete spectrum of the two-dimensional chiral biased bilayer graphene Hamiltonian $H(v) = \sigma_x(\partial_x^2 - \partial_y^2) + 2\sigma_y\partial_x\partial_y + D\sigma_z - v U(r) I_2$ on $L^2(\mathbb{R}^2;\mathbb{C}^2)$ (single valley and spin) for bias $D > 0$ and any nonzero bounded nonnegative radial potential $U \ge 0$ with finite moments $M_j = \int_0^\infty r^{j+1} U(r)\,dr$ ($j \le 6$). Because the band edge $\pm\sqrt{D^2 + p^4}$ is quartic at $p = 0$ for every $D > 0$ without parameter tuning, weak-coupling gap eigenvalues in $(-D, D)$ exist solely near $+D$ ($\varepsilon_m = D - E_m > 0$) and only in the three angular channels $m \in \{-1, 0, +1\}$ (each simple), while every $|m| \ge 2$ (including $m = -2$ despite lower spinor order $m + 2 = 0$) has a strictly positive threshold $v_c(m) > 0$. With $c = 1/(2D)$, the central mode collapses algebraically as $\sqrt{\varepsilon_0}/v \to \pi M_0/(4\sqrt{c})$, while the doublet $m = \pm 1$ shares the identical leading logarithmic rate $v\ln(1/\varepsilon_{\pm 1}) \to 8/(D M_2)$. Schur complementation of the Birman-Schwinger operator onto $Q = I - e e^*$ ($e = (r\sqrt{U}, 0)^T/\sqrt{M_2}$) resolves the degeneracy at second order: $v\ln(\varepsilon_-/\varepsilon_+) = (8T/(D M_2^2)) v^2 + o(v^2)$ as $v \to 0^+$, where $T = \int_0^\infty r U(r)(F_1(r)^2 - F_3(r)^2)\,dr > 0$ because the off-diagonal Hankel kernels $K_1(r, s) = \frac{1}{2}\min(r,s)/\max(r,s)$ and $K_3(r, s) = \mathbf{1}_{s < r}\frac{s}{2r}(1 - s^2/r^2)$ satisfy $0 \le K_3 < K_1$ pointwise, proving $m = -1$ binds strictly deeper than $m = +1$ unconditionally. Polynomial Hankel identities from explicit $K_1$, weighted positivity under continuity and integrability, conditional second-order subtraction, and an abstract compression inequality are formalized in Lean 4, while the Bessel transforms and spectral arguments remain in prose alongside numerical verification.

**Keywords.** bilayer graphene, quantum dot, Birman-Schwinger principle, pseudospin splitting, Hankel resolvent, weak-coupling bound states.

**MSC 2020.** 81Q10, 35P15, 35J47, 47A75.

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25840087](https://doi.org/10.5281/zenodo.25840087). Preprint. CC BY 4.0.*

# Introduction {#sec.intro}

In Bernal-stacked bilayer graphene under a perpendicular interlayer bias $D > 0$, low-energy single-valley, single-spin quasiparticles are governed by the effective two-band chiral Hamiltonian [MF06]
$$H(v) := H_0 - v U(r) I_2, \qquad H_0 := \sigma_x(\partial_x^2 - \partial_y^2) + 2\sigma_y\partial_x\partial_y + D\sigma_z, \tag{1.1}$$
where in matrix form $H_0 = \begin{pmatrix} D & (\partial_x - i\partial_y)^2 \\ (\partial_x + i\partial_y)^2 & -D \end{pmatrix}$, acting on $L^2(\mathbb{R}^2;\mathbb{C}^2)$, $\sigma_x, \sigma_y, \sigma_z$ are the Pauli matrices, $v > 0$ is the coupling strength, $r = \sqrt{x^2 + y^2}$, and $U \in L^\infty((0,\infty))$ is a nonzero, nonnegative radial potential satisfying the moment decay condition
$$\int_0^\infty (1 + r^6)\, U(r)\, r\,dr < \infty, \qquad M_j := \int_0^\infty r^{j+1} U(r)\,dr \quad (j \in \{0, 2, 4, 6\}). \tag{1.2}$$
Canonical smooth examples include $U(r) = \mathrm{sech}^2 r$ (with $M_0 = \ln 2$, $M_2 = \frac{9}{8}\zeta(3)$) and $U(r) = e^{-r^2}$ (with $M_0 = M_2 = 1/2$). Unlike scalar Schrödinger operators $-\Delta - vU$ in two dimensions [Sim76], where any shallow short-range well produces a single exponentially weak bound state $\exp(-C/v)$, or Rashba-Zeeman dots requiring exact tuning $\alpha_R^2 = 2D$ to reach a quartic dispersion floor, the free bilayer graphene dispersion $E_{\pm}(p) = \pm\sqrt{D^2 + p^4}$ exhibits a quartic edge $\pm(D + \frac{p^4}{2D} + O(p^8))$ around $p = 0$ for every $D > 0$ automatically.

Electrostatic confinement and quasibound states in circular bilayer graphene quantum dots have been studied numerically and via piecewise step models by Pereira, Vasilopoulos, and Peeters [PVP07] and Matulis and Peeters [MP08] (see [CN09], [MK13] for comprehensive reviews). For scalar higher-order Schrödinger operators $(-\Delta)^2 - v U$ in dimension two, Arazy and Zelenko [AZ06a, AZ06b] analyzed weak-coupling eigenvalues emerging from the continuous threshold, where rotational symmetry produces three-state behavior with degenerate logarithmic rates in $|m| = 1$ ([AZ06b, Theorem 4.3 and Example 4.1]) without spinor chirality or pseudospin splitting. On the rigorous operator-theoretic side for biased bilayer graphene, Ferrulli, Laptev, and Safronov [FLS16] and Cuenin [Cue19] established non-embedded $L^q$-norm eigenvalue localization estimates for potentials with complex and singular perturbations. However, no prior work appears to have established the sharp weak-coupling three-state count or resolved the second-order pseudospin splitting between $m = -1$ and $m = +1$ induced by the off-diagonal chirality of $H(v)$.

A literature search conducted on 30 December 2026 across arXiv, Crossref, Zenodo, GitHub, Hexagon, and the static Lean Zulip archive through 25 October 2026 (with OpenAlex returning HTTP 429 rate-limit errors, Zenodo returning partial timeouts, and MathSciNet, zbMATH, and Google Scholar not separately queried) found no prior proof of the exact weak-coupling bound-state count, the degenerate leading logarithmic doublet rate, or the signed second-order pseudospin splitting via off-diagonal Hankel kernels for (1.1).

Decomposing $L^2(\mathbb{R}^2;\mathbb{C}^2)$ by angular momentum $m \in \mathbb{Z}$, where the upper spinor carries angular harmonic $e^{im\theta}$ and the lower spinor carries $e^{i(m+2)\theta}$, let $H_m(v)$ denote the restriction of $H(v)$ to channel $m$, and define the channel critical coupling
$$v_c(m) := \inf\bigl\{v > 0 : \sigma_{\mathrm{disc}}(H_m(v)) \cap (-D, D) \neq \emptyset\bigr\}.$$
For any gap eigenvalue $E_m(v) \in (-D, D)$ near $+D$, write $\varepsilon_m(v) := D - E_m(v) > 0$, and set $c := 1/(2D)$. Our first theorem fixes the exact weak-coupling bound-state count for every $D > 0$ without parameter tuning.

```{=latex}
\begin{theorem}[Exact three-state weak-coupling count without parameter tuning]\label{thm.count}
Assume $D > 0$ and $U \in L^\infty((0,\infty))$ is nonzero and nonnegative with $\int_0^\infty (1 + r^6) U(r) r\,dr < \infty$. Then $\sigma_{\mathrm{ess}}(H(v)) = (-\infty, -D] \cup [D, \infty)$ for all $v \ge 0$, every channel has a finite threshold $v_c(m) < \infty$, and there exists $v_0 > 0$ such that for every $v \in (0, v_0)$:
\begin{enumerate}[label=(\arabic*)]
\item All gap eigenvalues of $H(v)$ in $(-D, D)$ lie near $+D$ (in particular, $\sigma_{\mathrm{disc}}(H(v)) \cap (-D, 0] = \emptyset$).
\item $H(v)$ possesses \emph{exactly three} bound states in $(-D, D)$ counting multiplicity: one simple ground-state eigenvalue $E_m(v) = D - \varepsilon_m(v)$ in each of the three channels $m \in \{-1, 0, +1\}$, and zero excited states in those channels.
\item Every angular channel with $|m| \ge 2$ satisfies a uniform threshold lower bound $v_c(m) \ge v_* > 0$ (including $m = -2$, despite its lower spinor component carrying angular order $m + 2 = 0$).
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-count
label: PROVED
certificate: results/exact_identities.txt
-->

Our second theorem characterizes the leading weak-coupling binding laws across the three critical channels $m \in \{-1, 0, +1\}$, showing that $m = -1$ and $m = +1$ are degenerate at leading logarithmic order.

```{=latex}
\begin{theorem}[Algebraic central mode versus degenerate leading logarithmic doublet]\label{thm.rates}
Under the hypotheses of Theorem~\ref{thm.count}, as $v \to 0^+$:
\begin{enumerate}[label=(\arabic*)]
\item \emph{Central channel ($m = 0$):} $v_c(0) = 0$ and the binding energy $\varepsilon_0(v) = D - E_0(v)$ collapses algebraically with exact rate
\[\lim_{v \to 0^+} \frac{\sqrt{\varepsilon_0(v)}}{v} = \frac{\pi M_0}{4\sqrt{c}} = \frac{\pi M_0 \sqrt{2D}}{4}.\]
\item \emph{Logarithmic doublet ($m = \pm 1$):} $v_c(-1) = v_c(+1) = 0$, and both channels share the \emph{identical} leading logarithmic binding rate
\[\lim_{v \to 0^+} v \ln\!\left(\frac{1}{\varepsilon_{\pm 1}(v)}\right) = \frac{8}{D M_2} = \frac{16c}{M_2}.\]
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-rates
label: PROVED
certificate: results/exact_identities.txt
-->

Because the leading logarithmic constants coincide identically for $m = -1$ and $m = +1$, breaking the doublet degeneracy requires resolving the Birman-Schwinger operator to second order. Projecting onto the rank-one mode $e = (r\sqrt{U}, 0)^T/\sqrt{M_2}$ via $Q = I - e e^*$ reveals an exact, unconditionally signed splitting governed by two off-diagonal Hankel kernels.

```{=latex}
\begin{theorem}[Unconditional signed second-order pseudospin splitting]\label{thm.split}
Under the hypotheses of Theorem~\ref{thm.count}, write $\varepsilon_- := \varepsilon_{-1}(v)$ and $\varepsilon_+ := \varepsilon_{+1}(v)$ for the $m = -1$ and $m = +1$ binding energies near $+D$. Define the off-diagonal Hankel kernels on $(0, \infty)^2$ by
\[K_1(r, s) := \frac{1}{2}\frac{\min(r, s)}{\max(r, s)}, \qquad K_3(r, s) := \mathbf{1}_{s < r}\,\frac{s}{2r}\left(1 - \frac{s^2}{r^2}\right), \tag{1.3}\]
and set $F_j(r) := \int_0^\infty K_j(r, s)\, s^2 U(s)\,ds$ for $j \in \{1, 3\}$. Then:
\begin{enumerate}[label=(\arabic*)]
\item Pointwise on $(0, \infty)^2$, $0 \le K_3(r, s) < K_1(r, s)$, and hence $0 \le F_3(r) < F_1(r)$ for all $r > 0$ and
\[T := \int_0^\infty r\, U(r)\,\bigl(F_1(r)^2 - F_3(r)^2\bigr)\,dr > 0.\]
\item Schur complementation of the Birman-Schwinger operator on $Q = I - e e^*$ yields the exact signed second-order asymptotic law
\[v \ln\!\left(\frac{\varepsilon_-(v)}{\varepsilon_+(v)}\right) = \frac{8 T}{D M_2^2}\, v^2 + o(v^2) \qquad (v \to 0^+). \tag{1.4}\]
In particular, $\varepsilon_-(v) > \varepsilon_+(v)$ (so $E_{-1}(v) < E_{+1}(v)$, meaning the $m = -1$ state binds strictly more deeply than $m = +1$) for every $D > 0$, every nonzero radial well $U \ge 0$ satisfying (1.2), and all sufficiently small $v > 0$.
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-split
label: PROVED
certificate: results/exact_identities.txt
-->

*Remark (Model scope and four-band context).* Theorems \ref{thm.count}--\ref{thm.split} hold for the chiral two-band effective Hamiltonian (1.1) at fixed valley ($K$) and spin. Reversing valley ($K \to K'$) exchanges the off-diagonal entries $(\partial_x \pm i\partial_y)^2$, which is implemented by complex conjugation $\psi \mapsto \bar{\psi}$ and maps upper angular momentum $m \mapsto -m$ (so $m = +1$ in valley $K'$ matches $m = -1$ in valley $K$). In the isotropic four-band bilayer model with Fermi scale $q = v_F p$ and interlayer hopping $\gamma_1$ [MK13, eqs. (43)-(44)], the lower squared branch exhibits a Mexican-hat minimum at $q_{\min} = D\sqrt{(2\gamma_1^2 + 4D^2)/(\gamma_1^2 + 4D^2)} \sim \sqrt{2}\,D$ (with dimensionless ratio $q_{\min}/\gamma_1 \sim \sqrt{2}\,D/\gamma_1$), rendering the $v \to 0^+$ limit nonuniform in $D/\gamma_1$; the present paper analyzes the two-band chiral operator (1.1) strictly.

Figure 1 displays the natural quartic dispersion of $H_0$ alongside the pointwise kernel gap $0 \le K_3(r, s) < K_1(r, s)$ that forces $T > 0$ unconditionally.

![Quartic bilayer dispersion $\pm\sqrt{D^2 + p^4}$ compared with the quadratic Dirac dispersion $\pm\sqrt{D^2 + p^2}$ at $D = 1$ (left), and the off-diagonal Hankel kernels $K_1(r, s)$ and $K_3(r, s)$ at $r = 1.5$ showing strict pointwise ordering $0 \le K_3 < K_1$ with $K_3(r, s) = 0$ for $s \ge r$ (right).](figures/fig1_quartic_band_and_kernels.pdf){width=98%}

<!-- audio-description
Two-panel figure. Panel (a) shows the symmetric bilayer dispersion bands plus or minus sqrt(D^2 + p^4) (solid blue) against Dirac bands plus or minus sqrt(D^2 + p^2) (dashed red) for D = 1, highlighting the flat quartic edge near +D and the spectral gap (-1, 1). Panel (b) plots K_1(1.5, s) (solid blue) and K_3(1.5, s) (dashed red) against radius s in [0, 3], with shaded positive gap K_1 - K_3 > 0 and K_3 vanishing for s >= 1.5.
-->

The rest of the paper is structured as follows. Section \ref{sec.hankel} establishes self-adjointness, Hilbert-Schmidt Birman-Schwinger compactness, the $E \le 0$ gap exclusion, and the partial-wave Hankel reduction. Section \ref{sec.count} proves the uniform $|m| \ge 2$ threshold bound, orthogonal-complement compression in $m \in \{-1, 0, +1\}$, and Theorems \ref{thm.count} and \ref{thm.rates}. Section \ref{sec.split} derives the $O(\sqrt{\varepsilon})$ operator expansion, Schur complementation, the exact off-diagonal Hankel kernel identity $K_3$ from $K_1$, and Theorem \ref{thm.split}. Section \ref{sec.verification} documents the Lean 4 formalization and pure-NumPy/mpmath/SymPy verification.

# Operator setup, essential spectrum, and radial Hankel reduction {#sec.hankel}

We first verify self-adjointness, essential spectrum, and the exact partial-wave decomposition of the Birman-Schwinger operator.

## Self-adjointness, Birman-Schwinger compactness, and $E \le 0$ exclusion {#sec.hankel.sa}

With the unitary 2D Fourier transform $(\mathcal{F}\psi)(p) = \frac{1}{2\pi}\int_{\mathbb{R}^2} e^{-i p\cdot x}\psi(x)\,dx$, partial derivatives act as $\partial_x \pm i\partial_y \mapsto i(p_x \pm i p_y) = i p e^{\pm i\theta_p}$ where $p = |p|$ and $\theta_p = \arg(p_x + i p_y)$. Consequently $(\partial_x \pm i\partial_y)^2 \mapsto -p^2 e^{\pm 2i\theta_p}$, and $H_0$ is unitarily equivalent to multiplication by
$$\widehat{H}_0(p) = \begin{pmatrix} D & -p^2 e^{-2i\theta_p} \\ -p^2 e^{2i\theta_p} & -D \end{pmatrix}, \qquad \widehat{H}_0(p)^2 = (D^2 + p^4) I_2. \tag{2.1}$$
Because $|\widehat{H}_0(p) \hat{\psi}(p)|^2 = (D^2 + p^4)|\hat{\psi}(p)|^2$, $H_0$ is self-adjoint on $\mathcal{D}(H_0) = H^2(\mathbb{R}^2;\mathbb{C}^2)$ with spectrum $\sigma(H_0) = \sigma_{\mathrm{ess}}(H_0) = (-\infty, -D] \cup [D, \infty)$.

```{=latex}
\begin{lemma}[Hilbert-Schmidt compactness, $E \le 0$ exclusion, and finite channel thresholds]\label{lem.sa}
Under the hypotheses of Theorem~\ref{thm.count}, define the Birman-Schwinger operator $K(E) := \sqrt{U}\,(H_0 - E)^{-1}\,\sqrt{U}$ for $E \in (-D, D)$. Then:
\begin{enumerate}[label=(\arabic*)]
\item $K(E)$ is a self-adjoint Hilbert-Schmidt operator on $L^2(\mathbb{R}^2;\mathbb{C}^2)$, and $\sigma_{\mathrm{ess}}(H(v)) = (-\infty, -D] \cup [D, \infty)$ for all $v \ge 0$. Moreover, $E \in (-D, D)$ is an eigenvalue of $H(v)$ of multiplicity $k$ if and only if $1/v$ is an eigenvalue of $K(E)$ of multiplicity $k$.
\item $K'(E) = \sqrt{U}\,(H_0 - E)^{-2}\,\sqrt{U} \ge 0$ on $(-D, D)$, so every positive eigenvalue $\mu_k(K_m(E))$ of each channel restriction $K_m(E)$ is continuous and strictly increasing in $E \in (-D, D)$.
\item For all $E \in (-D, 0]$, $\langle \psi, K(E)\psi \rangle \le (\|U\|_\infty / D)\|\psi\|^2$, so $H(v)$ has no eigenvalues in $(-D, 0]$ whenever $0 < v < D / \|U\|_\infty$.
\item For every $m \in \mathbb{Z}$, $\mu_1(K_m(0)) > 0$, and hence $v_c(m) \le 1/\mu_1(K_m(0)) < \infty$.
\end{enumerate}
\end{lemma}
```

<!-- statement
id: lem-sa
label: PROVED
certificate: results/exact_identities.txt
-->

```{=latex}
\begin{proof}
(1) Since $U \in L^\infty((0,\infty)) \cap L^1(\mathbb{R}^2)$ by (1.2) and $\|(\widehat{H}_0(p) - E I_2)^{-1}\| = (\sqrt{D^2 + p^4} - |E|)^{-1}$ (for $E \in (-D, D)$), the matrix kernel of $K(E)$ in mixed position-momentum variables has Hilbert-Schmidt norm bounded by
\[\begin{aligned}
\|K(E)\|_{\mathcal{S}_2}^2 &\le \|U\|_\infty \|(H_0 - E)^{-1}\sqrt{U}\|_{\mathcal{S}_2}^2 \\
&\le \frac{\|U\|_\infty}{(2\pi)^2} \left(\int_{\mathbb{R}^2} U(x)\,dx\right) \int_{\mathbb{R}^2} \frac{2\,dp}{(\sqrt{D^2 + p^4} - |E|)^2} < \infty,
\end{aligned}\]
because $p \mapsto (D^2 + p^4)^{-1}$ is integrable on $\mathbb{R}^2$. Hence $K(E)$ is Hilbert-Schmidt (and therefore compact) for every $E \in (-D, D)$, and $U(H_0 - i)^{-1}$ is compact (in fact Hilbert-Schmidt), so $\sigma_{\mathrm{ess}}(H(v)) = \sigma_{\mathrm{ess}}(H_0)$ by Weyl's theorem [RS78]. The Birman-Schwinger equivalence [Bir61, Sch61] follows from $(H_0 - E)\phi = v U \phi \iff \psi = v K(E)\psi$ via $\psi = \sqrt{U}\phi$ and $\phi = v(H_0 - E)^{-1}\sqrt{U}\psi$.

(2) Differentiating the resolvent identity gives $\frac{d}{dE}\langle \psi, K(E)\psi \rangle = \|(H_0 - E)^{-1}\sqrt{U}\psi\|^2 \ge 0$. If $K_m(E)\psi = \mu\psi$ with $\mu > 0$ and $\|\psi\| = 1$, then $\mu \neq 0$ forces $\sqrt{U}\psi \neq 0$ because $\mu\psi = \sqrt{U}(H_0 - E)^{-1}\sqrt{U}\psi$, and hence $\|(H_0 - E)^{-1}\sqrt{U}\psi\|^2 > 0$. By Courant-Fischer min-max and strict monotonicity on eigenspaces, every positive eigenvalue $\mu_k(K_m(E))$ is strictly increasing and continuous in $E \in (-D, D)$.

(3) Decompose $H_0 = H_0 P_+ + H_0 P_-$ using the spectral projections $P_{\pm}$ onto $\pm\sqrt{D^2 + p^4}$. On $\mathrm{ran}\,P_-$, $\lambda_-(p) - E \le -D - E < 0$ for all $E \in (-D, D)$, so $(H_0 - E)^{-1} P_- \le 0$. On $\mathrm{ran}\,P_+$, $\lambda_+(p) - E \ge D - E \ge D$ whenever $E \le 0$, giving $\langle \psi, K(E)\psi \rangle \le \langle \psi, \sqrt{U}(H_0 - E)^{-1} P_+ \sqrt{U}\psi \rangle \le (\|U\|_\infty/D)\|\psi\|^2$.

(4) Fix $m \in \mathbb{Z}$ and choose a nonzero radial upper-component test vector $\psi = (f, 0)^T \in \mathcal{H}_m$ supported inside $\{r > 0 : U(r) > 0\}$. Using (2.2) below at $E = 0$, $\langle \psi, K_m(0)\psi \rangle = D \int_0^\infty (p^4 + D^2)^{-1} |\mathcal{U}_{|m|}(\sqrt{U}f)(p)|^2 p\,dp > 0$ by injectivity of the Hankel transform $\mathcal{U}_{|m|}$, so $\mu_1(K_m(0)) > 0$ and $v_c(m) \le 1/\mu_1(K_m(0)) < \infty$.
\end{proof}
```

## Partial-wave Hankel unitary reduction {#sec.hankel.pw}

Decompose $L^2(\mathbb{R}^2;\mathbb{C}^2) = \bigoplus_{m \in \mathbb{Z}} \mathcal{H}_m$, where $\mathcal{H}_m$ consists of spinors in polar coordinates $(r, \theta)$ of the form
$$\psi(r, \theta) = \frac{1}{\sqrt{2\pi}} \begin{pmatrix} f(r) e^{i m \theta} \\ g(r) e^{i(m+2)\theta} \end{pmatrix}, \qquad f, g \in L^2((0,\infty), r\,dr).$$
For each integer $k \in \mathbb{Z}$, the unitary Hankel transform $\mathcal{U}_k : L^2((0,\infty), r\,dr) \to L^2((0,\infty), p\,dp)$ is defined by
$$(\mathcal{U}_k h)(p) := \int_0^\infty J_k(pr)\, h(r)\, r\,dr, \qquad \mathcal{U}_k^* = \mathcal{U}_k^{-1} = \mathcal{U}_k.$$
Applying the 2D Fourier transform to $\psi \in \mathcal{H}_m$ via the Jacobi-Anger integral $\frac{1}{2\pi}\int_0^{2\pi} e^{-i p r \cos(\theta - \theta_p) + i k \theta}\,d\theta = (-i)^k J_k(pr) e^{i k \theta_p}$ produces
$$(\mathcal{F}\psi)(p, \theta_p) = \frac{(-i)^m}{\sqrt{2\pi}} \begin{pmatrix} (\mathcal{U}_m f)(p)\, e^{i m \theta_p} \\ -(\mathcal{U}_{m+2} g)(p)\, e^{i(m+2)\theta_p} \end{pmatrix},$$
since $(-i)^{m+2} = -(-i)^m$. Acting with $(\widehat{H}_0(p) - E I_2)^{-1}$ cancels the phase factors $e^{\pm 2i\theta_p}$ and cancels the relative minus sign against the $-p^2$ off-diagonal entries of (2.1). Defining the unitary diagonal map $\mathcal{W}_m := \mathrm{diag}(\mathcal{U}_m, \mathcal{U}_{m+2})$, we obtain the exact channel representation.

```{=latex}
\begin{lemma}[Radial Hankel reduction of $K_m(E)$]\label{lem.hankel}
For each $m \in \mathbb{Z}$ and $E \in (-D, D)$, put $\delta := D^2 - E^2 > 0$. Under the orthogonal decomposition $L^2(\mathbb{R}^2;\mathbb{C}^2) = \bigoplus_{m\in\mathbb{Z}} \mathcal{H}_m$, the Birman-Schwinger operator splits as $K(E) = \bigoplus_{m\in\mathbb{Z}} K_m(E)$, where $K_m(E)$ on $L^2((0,\infty), r\,dr; \mathbb{C}^2)$ is given by
\[\begin{aligned}
K_m(E) &= \sqrt{U(r)}\, \mathcal{W}_m^*\, M_m(p, E)^{-1}\, \mathcal{W}_m\, \sqrt{U(r)}, \\
M_m(p, E)^{-1} &= \frac{1}{p^4 + \delta}\begin{pmatrix} D + E & p^2 \\ p^2 & E - D \end{pmatrix}.
\end{aligned} \tag{2.2}\]
Moreover, using $J_{-k}(x) = (-1)^k J_k(x)$, we have $J_k(pr)J_k(ps) = J_{|k|}(pr)J_{|k|}(ps)$ on both diagonal blocks, while for $m = -1$ the off-diagonal factor satisfies $J_{-1}(pr)J_1(ps) = -J_1(pr)J_1(ps)$, which preserves the spectrum and quadratic form norm after changing the lower-component sign.
\end{lemma}
```

<!-- statement
id: lem-hankel
label: PROVED
certificate: results/exact_identities.txt
-->

```{=latex}
\begin{proof}
Direct matrix inversion of $\begin{pmatrix} D - E & p^2 \\ p^2 & -D - E \end{pmatrix}$ gives determinant $(D-E)(-D-E) - p^4 = -(p^4 + D^2 - E^2) = -(p^4 + \delta)$ and adjugate $\begin{pmatrix} -D-E & -p^2 \\ -p^2 & D-E \end{pmatrix}$, yielding (2.2) (verified symbolically in \texttt{code/symbolic\_check.py}). The sign identity for $m = -1$ follows directly from $J_{-1} = -J_1$, corresponding to the unitary conjugation $\mathrm{diag}(1, -1)$ on $L^2((0,\infty), r\,dr;\mathbb{C}^2)$.
\end{proof}
```

# Three-state weak-coupling count and leading asymptotics {#sec.count}

We now prove the uniform $|m| \ge 2$ threshold lower bound, the rank-one orthogonal compression in $m \in \{-1, 0, +1\}$, and Theorems \ref{thm.count} and \ref{thm.rates}.

## Uniform Bessel remainders and positive-band compression {#sec.count.bessel}

```{=latex}
\begin{lemma}[Uniform Bessel remainders]\label{lem.bessel}
For every $x \ge 0$ and every $n \in \mathbb{Z}$, $|J_n(x)| \le 1$. Furthermore:
\begin{enumerate}[label=(\arabic*)]
\item For all $|n| \ge 2$ and all $x \ge 0$, $|J_n(x)| \le x^2 / 4$.
\item For $n = 0$, $|J_0(x) - 1| \le x^2 / 4$ for all $x \ge 0$.
\item For $n = 1$, $|J_1(x) - x/2| \le x^3 / 16$ for all $x \ge 0$ (and $J_{-1}(x) = -J_1(x)$).
\end{enumerate}
\end{lemma}
```

<!-- statement
id: lem-bessel
label: PROVED
certificate: results/exact_identities.txt
-->

```{=latex}
\begin{proof}
From Bessel's integral $J_n(x) = \frac{1}{2\pi}\int_{-\pi}^{\pi} e^{i(x\sin\theta - n\theta)}\,d\theta$, $|J_n(x)| \le 1$ is immediate. For $|n| \ge 2$, orthogonality gives $\int_{-\pi}^{\pi} (1 + ix\sin\theta) e^{-in\theta}\,d\theta = 0$, and the Taylor bound $|e^{i u} - 1 - i u| \le u^2/2$ yields $|J_n(x)| \le \frac{x^2}{4\pi}\int_{-\pi}^{\pi}\sin^2\theta\,d\theta = x^2/4$. Similarly, for $n = 0$, $|J_0(x) - 1| = |\frac{1}{2\pi}\int_{-\pi}^{\pi}(e^{ix\sin\theta} - 1 - ix\sin\theta)\,d\theta| \le x^2/4$. For $n = 1$, since $\int_{-\pi}^{\pi} \cos(x\sin\theta)\cos\theta\,d\theta = 0$, we have $J_1(x) = \frac{1}{2\pi}\int_{-\pi}^{\pi} \sin\theta \sin(x\sin\theta)\,d\theta$. Subtracting $\frac{x}{2} = \frac{1}{2\pi}\int_{-\pi}^{\pi} x\sin^2\theta\,d\theta$ and using $|\sin u - u| \le |u|^3/6$ together with $\frac{1}{2\pi}\int_{-\pi}^{\pi}\sin^4\theta\,d\theta = \frac{3}{8}$ gives $|J_1(x) - x/2| \le \frac{x^3}{6}\cdot\frac{3}{8} = \frac{x^3}{16}$.
\end{proof}
```

Near the upper band edge $E = D - \varepsilon$ ($\varepsilon \in (0, D)$), the positive-band multiplier $M_0(p) = \begin{pmatrix} D & p^2 \\ p^2 & -D \end{pmatrix}$ has upper eigenvalue $\lambda_+(p) = \sqrt{D^2 + p^4}$ and normalized unit eigenspinor $u_+(p) = (\alpha_+(p), \beta_+(p))^T$, where
\begin{equation}\tag{3.1}
\begin{aligned}
\alpha_+(p) &= \sqrt{\frac{\sqrt{D^2 + p^4} + D}{2\sqrt{D^2 + p^4}}} \in (0, 1], \\
\beta_+(p) &= \frac{p^2}{\sqrt{2\sqrt{D^2 + p^4}(\sqrt{D^2 + p^4} + D)}} \in \left[0, \frac{p^2}{2D}\right].
\end{aligned}
\end{equation}
Because the negative-band contribution $(H_0 - E)^{-1} P_- \le 0$ is nonpositive for all $E \in (0, D)$, any quadratic form upper bound for $K_m(E)$ reduces to bounding the positive-band form
$$\langle \psi, K_m(E)\psi \rangle \le \langle \psi, K_m^+(E)\psi \rangle = \int_0^\infty \frac{|\Phi_m[\psi](p)|^2}{\lambda_+(p) - D + \varepsilon}\, p\,dp, \tag{3.2}$$
where $\Phi_m[\psi](p) := \alpha_+(p)\, \mathcal{U}_{|m|}(\sqrt{U}\psi_1)(p) + \sigma_m \beta_+(p)\, \mathcal{U}_{|m+2|}(\sqrt{U}\psi_2)(p)$ with $\sigma_m \in \{\pm 1\}$.

```{=latex}
\begin{lemma}[Uniform $|m| \ge 2$ bound and rank-one orthogonal compression]\label{lem.compression}
Under the hypotheses of Theorem~\ref{thm.count}:
\begin{enumerate}[label=(\arabic*)]
\item There exists $M_{\mathrm{unif}} < \infty$, independent of $m$ and $\varepsilon \in (0, D)$, such that $\mu_1(K_m(D-\varepsilon)) \le M_{\mathrm{unif}}$ for all $|m| \ge 2$ and all $\varepsilon \in (0, D)$. Consequently $v_c(m) \ge v_* := 1/M_{\mathrm{unif}} > 0$ uniformly across all $|m| \ge 2$ (including $m = -2$).
\item Let $G_0 := (\sqrt{U}, 0)^T$ for $m = 0$ and $G_{\pm 1} := (r\sqrt{U}, 0)^T$ for $m = \pm 1$ in $L^2((0,\infty), r\,dr;\mathbb{C}^2)$. There exists $M_{\mathrm{comp}} < \infty$, independent of $\varepsilon \in (0, D)$, such that for every $m \in \{-1, 0, +1\}$,
\[\mu_2(K_m(D - \varepsilon)) \le \sup_{\|\psi\|=1,\; \psi \perp G_m} \langle \psi, K_m^+(D - \varepsilon)\psi \rangle \le M_{\mathrm{comp}} \qquad \forall \varepsilon \in (0, D).\]
\end{enumerate}
\end{lemma}
```

<!-- statement
id: lem-compression
label: PROVED
certificate: results/exact_identities.txt
-->

```{=latex}
\begin{proof}
Set $b := (\sqrt{D^2 + 1} + D)^{-1} > 0$. For $p \in [0, 1]$, $\lambda_+(p) - D = p^4 / (\sqrt{D^2 + p^4} + D) \ge b p^4$, while for $p \ge 1$, $\lambda_+(p) - D \ge \sqrt{D^2 + 1} - D = b > 0$. By (3.2), splitting the integral at $p = 1$ gives
\[\langle \psi, K_m^+(D - \varepsilon)\psi \rangle \le \int_0^1 \frac{|\Phi_m[\psi](p)|^2}{\varepsilon + b p^4}\,p\,dp + \frac{1}{b}\int_1^\infty |\Phi_m[\psi](p)|^2\,p\,dp.\]
By unitarity of $\mathcal{U}_k$ and $|\alpha_+(p)|, |\beta_+(p)| \le 1$, the high-momentum piece is bounded uniformly by $(2/b)\|U\|_\infty \|\psi\|^2$ for every $m \in \mathbb{Z}$.

(1) Fix $|m| \ge 2$. Since $|J_{|m|}(pr)| \le p^2 r^2 / 4$ by Lemma \ref{lem.bessel}(1) and $0 \le \beta_+(p) \le p^2/(2D)$ even when $m = -2$ (where $|m + 2| = 0$ and $|J_0(pr)| \le 1$), Cauchy-Schwarz yields
\[|\Phi_m[\psi](p)| \le \left(\frac{p^2}{4}\sqrt{M_4} + \frac{p^2}{2D}\sqrt{M_0}\right)\|\psi\| =: C_1 p^2 \|\psi\| \qquad \forall p \ge 0.\]
Hence $\int_0^1 \frac{|\Phi_m[\psi](p)|^2}{\varepsilon + b p^4} p\,dp \le C_1^2 \|\psi\|^2 \int_0^1 \frac{p^5\,dp}{\varepsilon + b p^4} \le \frac{C_1^2}{2b}\|\psi\|^2$, proving $\mu_1(K_m(D-\varepsilon)) \le M_{\mathrm{unif}} := \frac{C_1^2}{2b} + \frac{2\|U\|_\infty}{b}$ uniformly for $|m| \ge 2$.

(2) Fix $m \in \{-1, 0, +1\}$ and $\psi = (\psi_1, \psi_2)^T$ with $\|\psi\| = 1$ and $\psi \perp G_m$. Because $G_m$ is supported in the upper spinor component, $\psi \perp G_m$ implies $\int_0^\infty r^{|m|}\sqrt{U(r)}\,\psi_1(r)\,r\,dr = 0$. Let $P_0(x) := 1$ ($m=0$) and $P_{\pm 1}(x) := x/2$ ($m = \pm 1$). Subtracting $P_m(pr)$ inside the upper Hankel transform leaves $\langle \psi_1, \sqrt{U} P_m(p\cdot) \rangle = 0$ intact, so by Lemma \ref{lem.bessel}(2)-(3), $|\mathcal{U}_{|m|}(\sqrt{U}\psi_1)(p)| \le C_m p^2 \|\psi_1\|$ for all $p \in [0, 1]$ (with $C_0 = \sqrt{M_4}/4$ and $C_{\pm 1} = \sqrt{M_6}/16$). Meanwhile, the lower component carries $|\beta_+(p)| \le p^2/(2D)$, so $|\Phi_m[\psi](p)| \le C_m' p^2 \|\psi\|$ on $[0, 1]$ (as formalized abstractly in Lean 4 as \texttt{BilayerDot.uniform\_compression}). Integrating against $p\,dp/(\varepsilon + b p^4)$ and applying the Courant-Fischer min-max theorem over the codimension-one subspace $\{G_m\}^\perp$ gives $\mu_2(K_m(D-\varepsilon)) \le M_{\mathrm{comp}} < \infty$ uniformly in $\varepsilon \in (0, D)$.
\end{proof}
```

## Leading asymptotics and proofs of Theorems \ref{thm.count} and \ref{thm.rates} {#sec.count.proofs}

*Proof of Theorems \ref{thm.count} and \ref{thm.rates}.* By Lemma \ref{lem.sa}(1), $\sigma_{\mathrm{ess}}(H(v)) = (-\infty, -D] \cup [D, \infty)$. By Lemma \ref{lem.sa}(3)-(4), every channel has finite threshold $v_c(m) < \infty$, and for $0 < v < D/\|U\|_\infty$ there are no eigenvalues in $(-D, 0]$. By Lemma \ref{lem.compression}(1), no channel $|m| \ge 2$ can have a gap eigenvalue for $0 < v < v_*$, while by Lemma \ref{lem.compression}(2) none of the three critical channels $m \in \{-1, 0, +1\}$ can have a second eigenvalue in $(-D, D)$ for $0 < v < 1/M_{\mathrm{comp}}$.

To complete both theorems, set $e_0 := (\sqrt{U}, 0)^T / \sqrt{M_0}$ ($m=0$) and $e := (r\sqrt{U}, 0)^T / \sqrt{M_2}$ ($m = \pm 1$), both unit vectors in $L^2((0,\infty), r\,dr;\mathbb{C}^2)$, and evaluate $\mu_1(K_m(D - \varepsilon))$ as $\varepsilon \to 0^+$. Let $\delta = D^2 - (D - \varepsilon)^2 = 2D\varepsilon - \varepsilon^2$.

For $m = 0$, write $J_0(pr)J_0(ps) = 1 + (J_0(pr)J_0(ps) - 1)$ on $[0, 1]$ in the $(1,1)$ block of (2.2). Using $\int_0^1 \frac{p\,dp}{p^4 + \delta} = \frac{1}{2\sqrt{\delta}}\arctan(1/\sqrt{\delta}) = \frac{\pi}{4\sqrt{2D\varepsilon}} + O(1)$ and multiplying by $D + E = 2D - \varepsilon$, the rank-one term yields $\frac{\pi M_0\sqrt{2D}}{4\sqrt{\varepsilon}}\,e_0 e_0^*$. By Lemma \ref{lem.bessel}(2), $|J_0(pr)J_0(ps) - 1| \le \frac{1}{4}p^2(r^2 + s^2)$, whose contribution against $(2D)p/(p^4 + \delta)$ integrates to $O(\ln(1/\varepsilon))$; the $(1,2)$, $(2,1)$ blocks have $p^2 J_2(ps)J_0(pr) = O(p^4)$, contributing $O(1)$, and the $(2,2)$ block carries numerator $-\varepsilon$, contributing $O(\varepsilon\ln(1/\varepsilon))$. On $p \ge 1$, $(p^4 + \delta)^{-1}$ contributes $O(1)$. Hence
$$\begin{aligned}
\mu_1(K_0(D-\varepsilon)) &= \frac{\pi M_0\sqrt{2D}}{4\sqrt{\varepsilon}} + O\!\left(\ln\frac{1}{\varepsilon}\right) \\
&= \frac{\pi M_0}{4\sqrt{c\varepsilon}} + O\!\left(\ln\frac{1}{\varepsilon}\right) \qquad (\varepsilon \to 0^+).
\end{aligned}$$
Since $\mu_1(K_0(D-\varepsilon)) \to +\infty$ strictly monotonically as $\varepsilon \to 0^+$ (Lemma \ref{lem.sa}(2)), for all sufficiently small $v > 0$ there is a unique $\varepsilon_0(v) > 0$ solving $v\,\mu_1(K_0(D - \varepsilon_0)) = 1$, satisfying $v_c(0) = 0$ and $\sqrt{\varepsilon_0(v)}/v \to \pi M_0/(4\sqrt{c})$.

For $m = \pm 1$, we prove in Lemma \ref{lem.expansion} below that
$$K_m(D-\varepsilon) = \frac{D M_2}{8}\ln\!\left(\frac{1}{\varepsilon}\right) e e^* + R_m + O(\sqrt{\varepsilon}) \qquad (\varepsilon \to 0^+)$$
in operator norm, where $R_m$ is bounded and self-adjoint. Therefore $\mu_1(K_{\pm 1}(D-\varepsilon)) = \frac{D M_2}{8}\ln(1/\varepsilon) + O(1) \to +\infty$ as $\varepsilon \to 0^+$. Solving $v\,\mu_1(K_{\pm 1}(D-\varepsilon_{\pm 1})) = 1$ yields $v_c(\pm 1) = 0$ and $v\ln(1/\varepsilon_{\pm 1}(v)) \to 8/(D M_2) = 16c/M_2$. Choosing $v_{\mathrm{exist}} > 0$ small enough that $v\,\mu_1(K_m(D - \varepsilon)) = 1$ has a solution $\varepsilon_m(v) \in (0, D)$ in each $m \in \{-1, 0, +1\}$ for all $v \in (0, v_{\mathrm{exist}})$, and shrinking $v_0 \le \min(D/\|U\|_\infty, v_*, 1/M_{\mathrm{comp}}, v_{\mathrm{exist}})$ further using Theorem \ref{thm.rates} (to separate $\varepsilon_0(v)$ from $\varepsilon_{\pm 1}(v)$) and Theorem \ref{thm.split} (to separate $\varepsilon_-(v) > \varepsilon_+(v)$), ensures that for every $v \in (0, v_0)$, $H(v)$ has three simple gap eigenvalues in $(-D, D)$, one each in $m \in \{-1, 0, +1\}$. $\square$

# Second-order Schur complement and signed Hankel splitting {#sec.split}

We now expand $K_{\pm 1}(D - \varepsilon)$ to order $O(\sqrt{\varepsilon})$, perform Schur complementation on $Q = I - e e^*$, and derive the off-diagonal Hankel kernel representation of Theorem \ref{thm.split}.

## Asymptotic operator expansion and Schur complementation {#sec.split.schur}

```{=latex}
\begin{lemma}[$O(\sqrt{\varepsilon})$ Birman-Schwinger expansion for $m = \pm 1$]\label{lem.expansion}
Set $e := (r\sqrt{U}, 0)^T / \sqrt{M_2}$ and $a := D M_2 / 8$. For $m \in \{-1, +1\}$, as $\varepsilon \to 0^+$, the radial Birman-Schwinger operator (2.2) obeys the Hilbert-Schmidt norm expansion
\[K_m(D - \varepsilon) = a \ln\!\left(\frac{1}{\varepsilon}\right) e e^* + R_m + O(\sqrt{\varepsilon}), \tag{4.1}\]
where the $\varepsilon$-independent self-adjoint Hilbert-Schmidt operator $R_m = \begin{pmatrix} R^{(11)} & R_m^{(12)} \\ (R_m^{(12)})^* & 0 \end{pmatrix}$ has upper-left block $R^{(11)}$ independent of $m \in \{-1, +1\}$ and off-diagonal kernel
\begin{equation}\tag{4.2}
(R_m^{(21)} f)(r) = \sigma_m \sqrt{U(r)} \int_0^\infty K_{|m+2|}^{\mathrm{off}}(r, s) \sqrt{U(s)}\, f(s)\, s\,ds,
\end{equation}
with $K_j^{\mathrm{off}}(r, s) := \int_0^\infty J_j(pr) J_1(ps) \frac{dp}{p}$ and $\sigma_{-1} = -1, \sigma_{+1} = +1$.
\end{lemma}
```

<!-- statement
id: lem-expansion
label: PROVED
certificate: results/exact_identities.txt
-->

```{=latex}
\begin{proof}
Write $\delta = 2D\varepsilon - \varepsilon^2$. In the $(1,1)$ block of (2.2), split the multiplier kernel as
\[\begin{aligned}
\frac{2D-\varepsilon}{p^4 + \delta} J_1(pr) J_1(ps) &= \mathbf{1}_{p \le 1}\frac{2D}{p^4 + \delta}\frac{p^2 r s}{4} + \mathbf{1}_{p \le 1}\frac{2D}{p^4}\left(J_1(pr)J_1(ps) - \frac{p^2 r s}{4}\right) \\
&\quad + \mathbf{1}_{p > 1}\frac{2D}{p^4} J_1(pr)J_1(ps) + E_{11}(p; r, s, \varepsilon).
\end{aligned}\]
The first term integrates exactly to $\frac{D r s}{8}\ln\frac{1+\delta}{\delta} = \frac{D r s}{8}\ln\frac{1}{\varepsilon} - \frac{D r s}{8}\ln(2D) + O(\varepsilon)$, producing $a \ln(1/\varepsilon) e e^*$ together with the $m$-independent shift $-\frac{D M_2}{8}\ln(2D) e e^*$ absorbed into $R^{(11)}$. By Lemma \ref{lem.bessel}(3), $|J_1(pr)J_1(ps) - \frac{p^2 r s}{4}| \le C p^4 (r^3 s + r s^3)$ on $p \in [0, 1]$, so the second and third terms define a Hilbert-Schmidt operator $R^{(11)}$ (using $M_2, M_4, M_6 < \infty$), identical for $m = -1$ and $m = +1$ since $J_{-1}(pr)J_{-1}(ps) = J_1(pr)J_1(ps)$. The error $E_{11}$ consists of replacing $\frac{2D-\varepsilon}{p^4+\delta}$ by $\frac{2D}{p^4}$, costing $O(\varepsilon\ln(1/\varepsilon))$ from the $-\varepsilon$ numerator and $2D\delta \int_0^1 \frac{p^5\,dp}{p^4(p^4+\delta)} = 2D\delta\int_0^1 \frac{p\,dp}{p^4+\delta} = O(\sqrt{\delta}) = O(\sqrt{\varepsilon})$ on $p \in [0, 1]$ (plus $O(\varepsilon)$ on $p > 1$).

In the off-diagonal blocks $(2,1)$ and $(1,2)$, Lemma \ref{lem.bessel}(1)-(3) gives $|J_{|m+2|}(pr) J_1(ps)|/p \le C p r s$ on $p \in (0, 1]$, while Cauchy-Schwarz together with the Weber-Schafheitlin $L^2$ identity $\int_0^\infty J_n(t)^2 \frac{dt}{t} = \frac{1}{2n}$ ($n \ge 1$) bounds $\int_1^\infty |J_{|m+2|}(pr) J_1(ps)| \frac{dp}{p} \le \frac{1}{2\sqrt{|m+2|}} \le \frac{1}{2}$ uniformly in $r, s > 0$ (for $|m+2| \in \{1, 3\}$). Thus the limiting integral $\int_0^\infty J_{|m+2|}(pr) J_1(ps)\frac{dp}{p}$ converges absolutely for all $r, s > 0$ and defines a Hilbert-Schmidt kernel (using $M_2, M_4 < \infty$) matching (4.2), with $\sigma_{-1} = -1$ from $J_{-1} = -J_1$. Subtracting $\frac{p^2}{p^4+\delta}$ from $\frac{1}{p^2}$ produces the difference $\frac{\delta}{p^2(p^4+\delta)}$, whose integral against $p^2 \cdot p\,dp$ on $[0, 1]$ is $\delta\int_0^1 \frac{p\,dp}{p^4+\delta} = O(\sqrt{\varepsilon})$, and on $[1, \infty)$ is $O(\varepsilon)$. Finally, the $(2,2)$ block has numerator $E - D = -\varepsilon$, whose integral against $p\,dp/(p^4+\delta)$ on $[0, 1]$ (bounded by $C p^2 r s$) and $[1, \infty)$ is $O(\varepsilon \ln(1/\varepsilon))$. Thus all remainders have Hilbert-Schmidt norm $O(\sqrt{\varepsilon})$.
\end{proof}
```

```{=latex}
\begin{lemma}[Schur complementation on $Q = I - e e^*$]\label{lem.schur}
Set $Q := I - e e^*$, $b := \langle e, R_m e \rangle = \langle e_1, R^{(11)} e_1 \rangle$ (independent of $m = \pm 1$), and $d_m := \|Q R_m e\|^2$ for $m \in \{-1, +1\}$. Assume $d_- > d_+$. Then as $v \to 0^+$, the binding energies $\varepsilon_m(v)$ satisfy
\[a v \ln\!\left(\frac{1}{\varepsilon_m(v)}\right) = 1 - b v - d_m v^2 + o(v^2) \qquad (m \in \{-1, +1\}), \tag{4.3}\]
and consequently
\[v \ln\!\left(\frac{\varepsilon_-(v)}{\varepsilon_+(v)}\right) = \frac{d_- - d_+}{a}\, v^2 + o(v^2), \tag{4.4}\]
with $\varepsilon_-(v) > \varepsilon_+(v)$ for all sufficiently small $v > 0$.
\end{lemma}
```

<!-- statement
id: lem-schur
label: PROVED
certificate: results/exact_identities.txt
-->

```{=latex}
\begin{proof}
Write $L := \ln(1/\varepsilon) \to +\infty$ and $\mu = \mu_1(K_m(D - \varepsilon)) = a L + O(1)$. Decomposing a ground-state eigenvector $\psi = e + w$ with $w \in \mathrm{ran}\,Q$ ($\langle e, \psi \rangle = 1$), the eigenvalue equation $K_m(D - \varepsilon)\psi = \mu \psi$ splits via (4.1) into
\[\begin{aligned}
a L + b + \langle R_m e, w \rangle + O(\sqrt{\varepsilon}(1 + \|w\|)) &= \mu, \\
(\mu I - Q R_m Q + O(\sqrt{\varepsilon}))\, w &= Q R_m e + O(\sqrt{\varepsilon}).
\end{aligned}\]
Since $\|Q R_m Q\| = O(1)$ and $\mu = a L + O(1)$, for large $L$ the operator $(\mu I - Q R_m Q + O(\sqrt{\varepsilon}))|_{\mathrm{ran}\,Q}$ is invertible with inverse $(a L)^{-1} Q + O(L^{-2})$. Thus $w = (a L)^{-1} Q R_m e + O(L^{-2})$ (note $\sqrt{\varepsilon} = e^{-L/2} = O(L^{-2})$), and substituting into the first equation yields
\[\mu = a L + b + \frac{\|Q R_m e\|^2}{a L} + O(L^{-2}) = a L + b + \frac{d_m}{a L} + O(L^{-2}).\]
Setting $v \mu = 1$ at $L = L_m := \ln(1/\varepsilon_m(v))$ gives $a v L_m = 1 - b v - \frac{d_m v}{a L_m} + O(v L_m^{-2})$. Since $a v L_m = 1 + O(v)$, we have $(a L_m)^{-1} = v + O(v^2)$ and $v L_m^{-2} = O(v^3)$, yielding (4.3). Applying \texttt{BilayerDot.doublet\_second\_order} (formalized in Lean 4 on the asymptotic expansion hypothesis (4.3)) immediately implies (4.4) and eventual positivity $\varepsilon_-(v) > \varepsilon_+(v)$.
\end{proof}
```

## Exact off-diagonal Hankel kernels and proof of Theorem \ref{thm.split} {#sec.split.kernels}

To evaluate $d_- - d_+ = \|Q R_{-1} e\|^2 - \|Q R_{+1} e\|^2$, observe that $e = (e_1, 0)^T$ lies entirely in the upper spinor component while $R^{(11)}$ is identical for $m = -1$ and $m = +1$ (Lemma \ref{lem.expansion}). Hence the upper component of $Q R_m e$ equals $(I - e_1 e_1^*) R^{(11)} e_1$ for both $m = -1$ and $m = +1$, canceling identically in $d_- - d_+$. Meanwhile, $Q = I - e e^*$ acts as the identity on the lower spinor component, so
$$d_- - d_+ = \|(R_{-1} e)_2\|^2 - \|(R_{+1} e)_2\|^2 = \frac{1}{M_2} \int_0^\infty r\, U(r)\,\bigl(F_1(r)^2 - F_3(r)^2\bigr)\,dr = \frac{T}{M_2}, \tag{4.5}$$
where $F_j(r) = \int_0^\infty K_j(r, s)\, s^2 U(s)\,ds$ with $K_j(r, s) := \int_0^\infty J_j(pr) J_1(ps) \frac{dp}{p}$ for $j \in \{1, 3\}$.

```{=latex}
\begin{lemma}[Exact Hankel kernels $K_1, K_3$ and strict positivity $T > 0$]\label{lem.hankel_kernels}
For all $r, s > 0$, the off-diagonal Hankel integrals evaluate explicitly to
\begin{equation}\tag{4.6}
\begin{aligned}
K_1(r, s) &= \frac{1}{2}\frac{\min(r, s)}{\max(r, s)}, \\
K_3(r, s) &= \frac{4}{r^3}\int_0^r t^2 K_1(t, s)\,dt - K_1(r, s) = \mathbf{1}_{s < r}\,\frac{s}{2r}\left(1 - \frac{s^2}{r^2}\right).
\end{aligned}
\end{equation}
In particular, $0 \le K_3(r, s) < K_1(r, s)$ pointwise for all $r, s > 0$, and $T > 0$ for every nonzero nonnegative radial potential $U$ satisfying (1.2).
\end{lemma}
```

<!-- statement
id: lem-hankel-kernels
label: PROVED
certificate: results/exact_identities.txt
-->

```{=latex}
\begin{proof}
The order-1 radial Laplacian Green identity $K_1(r, s) = \int_0^\infty J_1(pr) J_1(ps)\frac{dp}{p} = \frac{1}{2}\frac{\min(r,s)}{\max(r,s)}$ is standard (Weber-Schafheitlin integral, matching $r$ and $1/r$ at $r = s$ with unit flux jump). For $j = 3$, the Bessel recurrence $J_3(pr) = \frac{4}{pr}J_2(pr) - J_1(pr)$ combined with $\frac{d}{dt}[t^2 J_2(pt)] = p t^2 J_1(pt)$ gives $r^2 J_2(pr) = p \int_0^r t^2 J_1(pt)\,dt$, and hence
\[J_3(pr) = \frac{4}{r^3}\int_0^r t^2 J_1(pt)\,dt - J_1(pr).\]
Multiplying by $J_1(ps)/p$ and integrating over $p \in (0, \infty)$ (Fubini's theorem holds on $(0, R)$ by $|J_1(pt)J_1(ps)|/p \le C t s p$, and dominated convergence passes to $R \to \infty$ since Cauchy-Schwarz and $\int_0^\infty J_1(u)^2\,du/u = \frac{1}{2}$ bound $\int_0^R |J_1(pt)J_1(ps)|\frac{dp}{p} \le \frac{1}{2}$ uniformly on $t \in [0, r]$) yields the integral formula in (4.6). Evaluating the two elementary polynomial integrals in the inner ($0 < r \le s$) and outer ($0 < s < r$) regimes (formalized in Lean 4 as \texttt{BilayerDot.hankel31\_inner} and \texttt{BilayerDot.hankel31\_outer} and verified symbolically in \texttt{code/symbolic\_check.py}) gives $K_3(r, s) = 0$ for $r \le s$ and $K_3(r, s) = \frac{s}{2r}(1 - s^2/r^2)$ for $s < r$. Since $0 < s < r \implies 0 < (s/r)^2 < 1$, we have $0 \le K_3(r, s) < K_1(r, s)$ for all $r, s > 0$. Positivity $T > 0$ then follows from $0 \le F_3(r) < F_1(r)$ on $(0, \infty)$ whenever $U \ge 0$ is nonzero (formalized in Lean 4 as \texttt{BilayerDot.weighted\_split\_pos} for continuous nonzero $U \ge 0$, and holding identically for bounded measurable nonzero $U \ge 0$ by positivity on a set of positive measure).
\end{proof}
```

*Proof of Theorem \ref{thm.split}.* Part (1) is Lemma \ref{lem.hankel_kernels}. Substituting $d_- - d_+ = T/M_2 > 0$ from (4.5) and $a = D M_2 / 8$ from Lemma \ref{lem.expansion} into Lemma \ref{lem.schur} yields
$$\frac{d_- - d_+}{a} = \frac{T / M_2}{D M_2 / 8} = \frac{8 T}{D M_2^2} > 0,$$
which proves (1.4) and $\varepsilon_-(v) > \varepsilon_+(v)$ for all sufficiently small $v > 0$. $\square$

# Formalization and numerical verification {#sec.verification}

Five core analytic lemmas are formalized in Lean 4 on Mathlib v4.36.0 (`lean/BilayerDot/Core.lean`, compact statement boundary `lean/Challenge.lean`) with zero `sorry` and standard axioms `[propext, Classical.choice, Quot.sound]` only, verified via `lake build`, `lake env lean AxiomsCheck.lean`, `lake env leanchecker BilayerDot.Core`, and `lean-challenge-check`. Specifically, Lean evaluates the polynomial Hankel recurrence assuming the explicit kernel formula for $K_1$, proves weighted integral positivity under continuity and integrability, formalizes the conditional asymptotic subtraction step, and verifies an abstract inner-product compression inequality; the Bessel integral transforms, compactness estimates, and operator-spectral steps remain in prose:

1. `BilayerDot.hankel31_inner`: exact evaluation of $(4/r^3)\int_0^r t^2 K_1(t, s)\,dt - K_1(r, s) = K_3(r, s) = 0$ and $0 \le K_3 < K_1$ for $0 < r \le s$ (from explicit $K_1$).
2. `BilayerDot.hankel31_outer`: exact evaluation of $(4/r^3)\int_0^r t^2 K_1(t, s)\,dt - K_1(r, s) = K_3(r, s) = \frac{s}{2r}(1 - s^2/r^2)$ and $0 < K_3 < K_1$ for $0 < s < r$ (from explicit $K_1$).
3. `BilayerDot.weighted_split_pos`: for any continuous nonzero $U \ge 0$ on $(0, \infty)$ with finite weighted integrals, $0 \le F_3(r) < F_1(r)$ for all $r > 0$ and $T = \int_0^\infty r U(r)(F_1(r)^2 - F_3(r)^2)\,dr > 0$.
4. `BilayerDot.doublet_second_order`: assuming the asymptotic hypothesis (4.3) for two positive branches $\varepsilon_\pm(v) \to 0^+$ with common $a > 0$ and $b$, errors $o(v^2)$, and $d_- > d_+$, proves $v\ln(\varepsilon_-/\varepsilon_+)/v^2 \to (d_- - d_+)/a$ and eventual ordering $\varepsilon_+ < \varepsilon_-$ as $v \to 0^+$.
5. `BilayerDot.uniform_compression`: complex inner-product-space bound $p\|\langle x, F \rangle\|^2 / (\delta + p^4) \le C^2 p \|x\|^2$ for $F = a G + R$, $x \perp G$, and $\|R\| \le C p^2$.

The unbounded operator, Hilbert-Schmidt compactness, Bessel remainder, and Schur-complement convergence steps are proved in prose in Sections \ref{sec.hankel}--\ref{sec.split} (inventoried in `PROVENANCE.md`). Independently, `code/symbolic_check.py` verifies the symbolic Hankel primitives, free resolvent, and Schur algebra in SymPy, while `code/verify_bilayer_dot.py` (pure NumPy and 50-digit `mpmath`, zero SciPy) cross-checks the Bessel evaluator to $1.42 \times 10^{-16}$, verifies $0 \le K_3 < K_1$ and exact moments ($M_0 = \ln 2$, $M_2 = \frac{9}{8}\zeta(3)$ for $U(r) = \mathrm{sech}^2 r$), computes $T = 0.0350266666$ and $8T/(D M_2^2) = 0.15322643$ ($D = 1$), confirms $v_c(m) > 0$ across $|m| \ge 2$ (including $v_1(10^{-8}) = 4.750340$ at $m = -2$), and verifies Birman-Schwinger log-root convergence $v\ln(\varepsilon_-/\varepsilon_+)/v^2 \to 0.15322643$ down to $v = 0.20$ ($\varepsilon_{\pm 1} \approx 1.5 \times 10^{-14}$), cross-checked directly against the shifted momentum-space Hamiltonian for $v \ge 0.35$ (Table 1).

| $v$ | $\varepsilon_{-1}(v)$ | $\varepsilon_{+1}(v)$ | $v\ln(1/\varepsilon_{-1})$ | $v\ln(1/\varepsilon_{+1})$ | $v\ln(\varepsilon_-/\varepsilon_+)/v^2$ |
|---:|---:|---:|---:|---:|---:|
| $0.80$ | $8.60463 \times 10^{-5}$ | $7.48351 \times 10^{-5}$ | $7.488500$ | $7.600178$ | $0.174497$ |
| $0.60$ | $6.59341 \times 10^{-6}$ | $5.95444 \times 10^{-6}$ | $7.157664$ | $7.218824$ | $0.169889$ |
| $0.45$ | $2.31274 \times 10^{-7}$ | $2.14650 \times 10^{-7}$ | $6.875849$ | $6.909416$ | $0.165761$ |
| $0.35$ | $5.21178 \times 10^{-9}$ | $4.92300 \times 10^{-9}$ | $6.675321$ | $6.695272$ | $0.162867$ |
| $0.30$ | $3.06259 \times 10^{-10}$ | $2.91781 \times 10^{-10}$ | $6.571977$ | $6.586505$ | $0.161422$ |
| $0.25$ | $5.83457 \times 10^{-12}$ | $5.60580 \times 10^{-12}$ | $6.466805$ | $6.476805$ | $0.159995$ |
| $0.20$ | $1.54758 \times 10^{-14}$ | $1.49927 \times 10^{-14}$ | $6.359899$ | $6.366243$ | $0.158591$ |

: Birman-Schwinger log-root doublet convergence for $U(r) = \mathrm{sech}^2 r$, $D = 1$ (`results/verify_bilayer_dot.txt`, cross-checked directly against the shifted momentum-space Hamiltonian for $v \ge 0.35$). As $v \to 0^+$, $v\ln(1/\varepsilon_{\pm 1}) \to 8/(D M_2) = 5.915786$ and $v\ln(\varepsilon_-/\varepsilon_+)/v^2 \to 8T/(D M_2^2) = 0.153226$.

Figure 2 illustrates both the three-state Birman-Schwinger separation across $m = 0$ and $|m| \ge 2$ (including $m = -2$) and the second-order doublet splitting convergence of Table 1.

![Channel separation at $D = 1$, $U(r) = \mathrm{sech}^2 r$: Birman-Schwinger threshold ratios for $m = 0$ and positive thresholds for $|m| \ge 2$ including $m = -2$ (left), and Birman-Schwinger log-root convergence of $v\ln(\varepsilon_-/\varepsilon_+)/v^2$ toward $8T/(D M_2^2) = 0.153226$ down to $v = 0.20$ with inset showing the common leading rate $8/(D M_2) = 5.916$ (right).](figures/fig2_three_state_thresholds.pdf){width=98%}

<!-- audio-description
Two-panel figure for U(r) = sech^2(r) and D = 1. Left panel (a) plots Birman-Schwinger threshold couplings v_1(epsilon) against binding energy epsilon on a reversed log scale: m = 0 normalized ratio converges to 1.0 (red), while m = -2 (blue, near 4.75), m = +2 (green, near 10.79), and m = -3 (purple, near 13.91) stay strictly positive. Right panel (b) plots v ln(eps_- / eps_+)/v^2 against depth v from 0.80 down to 0.20, converging smoothly toward the dashed horizontal limit 0.153226, with an inset showing both m = -1 and m = +1 approaching their common leading rate 5.916.
-->

In Figure 2(a), the $m = 0$ curve collapses to its algebraic threshold law while all higher angular channels $|m| \ge 2$ remain bounded away from $v = 0$; in Figure 2(b), the normalized splitting ratio monotonically approaches the asymptotic limit $8T/(D M_2^2) = 0.153226$ down to $v = 0.20$ while both doublet branches tend toward $8/(D M_2) = 5.916$.

# Concluding remarks {#sec.concluding}

We have established the weak-coupling discrete spectrum of the two-dimensional chiral biased bilayer graphene quantum dot (1.1) for every bias $D > 0$ and every nonzero bounded nonnegative radial potential $U \ge 0$ satisfying (1.2). Because the band edge $\pm\sqrt{D^2 + p^4}$ is quartic without parameter tuning, gap states for small $v > 0$ appear solely near $+D$ and only in the three simple channels $m \in \{-1, 0, +1\}$, with algebraic scaling in $m = 0$ and a common leading logarithmic rate $8/(D M_2)$ in $m = \pm 1$. Schur complementation onto $Q = I - e e^*$ resolves the doublet degeneracy at second order, expressing $v\ln(\varepsilon_-/\varepsilon_+)$ through the positive weighted difference $T$ of the off-diagonal Hankel kernels $0 \le K_3 < K_1$ and proving unconditionally that $m = -1$ binds strictly deeper than $m = +1$.

These results are scoped strictly to the two-band chiral effective Hamiltonian (1.1) at single valley and spin for nonzero bounded nonnegative rapidly decaying radial potentials in the limit $v \to 0^+$. Higher coupling thresholds, four-band Mexican-hat corrections, and non-radial or sign-indefinite potentials lie outside the scope of the present theorems.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/bilayer-graphene-dot-second-order-pseudospin-split (DOI: 10.5281/zenodo.25840087).

Verification uses pure NumPy and `mpmath` with zero SciPy dependency (`code/verify_bilayer_dot.py`, generating `results/verify_bilayer_dot.txt`), SymPy for symbolic kernel and resolvent checks (`code/symbolic_check.py`), `matplotlib` for figure generation (`code/make_figures.py`), and Lean 4 v4.36.0 with Mathlib (`lean/BilayerDot/Core.lean`, `lean/Challenge.lean`, `lean/AxiomsCheck.lean`), verified via `lake build`, `lake env lean AxiomsCheck.lean` (confirming standard axioms `[propext, Classical.choice, Quot.sound]` only), `ulimit -s unlimited && lake env leanchecker BilayerDot.Core`, and `lean-challenge-check`. All commands can be replayed via `Makefile` (`make check`, `make symbolic`, `make figures`, `make pdf`, `make lean`, `make verify-sums`).

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to E. McCann and V. I. Fal'ko, whose chiral effective Hamiltonian for biased bilayer graphene in *Landau-level degeneracy and quantum Hall effect in a graphite bilayer* [MF06], and F. Ferrulli, A. Laptev, and O. Safronov, whose spectral analysis in *Eigenvalues of the bilayer graphene operator with a complex valued potential* [FLS16], provided the physical and operator-theoretic foundation built on here.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, Lean formalization, checks, literature search, figures and drafting.

# References {#sec.refs .unnumbered}

- **[AZ06a]** J. Arazy, L. Zelenko, *Virtual eigenvalues of the high order Schrödinger operator. I*, Integral Equations Operator Theory **55** (2006), no. 2, 189-231, doi:10.1007/s00020-005-1389-x.
- **[AZ06b]** J. Arazy, L. Zelenko, *Virtual eigenvalues of the high order Schrödinger operator. II*, Integral Equations Operator Theory **55** (2006), no. 3, 305-345, doi:10.1007/s00020-005-1390-4.
- **[Bir61]** M. Š. Birman, *On the spectrum of singular boundary-value problems*, Mat. Sb. (N.S.) **55(97)** (1961), no. 2, 125-174.
- **[CN09]** A. H. Castro Neto, F. Guinea, N. M. R. Peres, K. S. Novoselov, A. K. Geim, *The electronic properties of graphene*, Rev. Mod. Phys. **81** (2009), 109-162, doi:10.1103/RevModPhys.81.109.
- **[Cue19]** J.-C. Cuenin, *Eigenvalue estimates for bilayer graphene*, Ann. Henri Poincaré **20** (2019), 1501-1516, doi:10.1007/s00023-019-00770-x, arXiv:1805.10648.
- **[FLS16]** F. Ferrulli, A. Laptev, O. Safronov, *Eigenvalues of the bilayer graphene operator with a complex valued potential*, Anal. Math. Phys. **9** (2019), 1535-1546, doi:10.1007/s13324-018-0262-4, arXiv:1612.05304.
- **[MF06]** E. McCann, V. I. Fal'ko, *Landau-level degeneracy and quantum Hall effect in a graphite bilayer*, Phys. Rev. Lett. **96** (2006), 086805, doi:10.1103/PhysRevLett.96.086805, arXiv:cond-mat/0510237.
- **[MK13]** E. McCann, M. Koshino, *The electronic properties of bilayer graphene*, Rep. Prog. Phys. **76** (2013), 056503, doi:10.1088/0034-4885/76/5/056503, arXiv:1205.6953.
- **[MP08]** A. Matulis, F. M. Peeters, *Quasibound states of quantum dots in single and bilayer graphene*, Phys. Rev. B **77** (2008), 115423, doi:10.1103/PhysRevB.77.115423, arXiv:0711.4446.
- **[PVP07]** J. Milton Pereira, P. Vasilopoulos, F. M. Peeters, *Tunable quantum dots in bilayer graphene*, Nano Lett. **7** (2007), no. 4, 946-949, doi:10.1021/nl062967s, arXiv:cond-mat/0703194.
- **[RS78]** M. Reed, B. Simon, *Methods of Modern Mathematical Physics. IV. Analysis of Operators*, Academic Press, New York, 1978.
- **[Sch61]** J. Schwinger, *On the bound states of a given potential*, Proc. Natl. Acad. Sci. USA **47** (1961), no. 1, 122-129, doi:10.1073/pnas.47.1.122.
- **[Sim76]** B. Simon, *The bound state of weakly coupled Schrödinger operators in one and two dimensions*, Ann. Physics **97** (1976), no. 2, 279-288, doi:10.1016/0003-4916(76)90038-5.
