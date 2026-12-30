# Provenance

Author model family: Gemini (Google)
Referee model family: ChatGPT (OpenAI), Qwen (Alibaba)
Priority auditor model family: ChatGPT (OpenAI)

Paper: "Signed Second-Order Pseudospin Logarithmic Splitting in a 2D Biased Bilayer Graphene Quantum Dot", author Michaël Perreault. Dates are UTC.

## Commit log

| Date (UTC) | Commit | Milestone |
|---|---|---|
| 2026-12-30 | `618aa040e` | Lean 4 formalization (`lean/BilayerDot/Core.lean` and `lean/Challenge.lean`), pure-NumPy/mpmath verification suite, SymPy symbolic check, publication figures, manuscript (`paper.md`), companion introduction (`intro/intro.md`), Round 1-3 referee fixes (`Verdict: ACCEPT`), and literature/news/Zulip/bibliography checks. |
| 2026-12-30 | pending | Cross-family adversarial referee reviews, writing review, gate assessment, and Part A pass record. |

## Authorship

- Idea and mathematical direction: Michaël Perreault, ORCID 0009-0003-0017-7658 (Independent researcher).
- AI assistance: disclosed in the `Use of AI` section using canonical product-family names (`Gemini (Google)`, `ChatGPT (OpenAI)`, `Grok (xAI)`, and `Qwen (Alibaba)`). None of them is a named author.
- Prior work by others is cited in the paper.

## Unformalized-Prose Lemma Inventory

| Lemma / Result | Status (new or cited) | Why not in Lean/C99 | Checked by independent referee family |
|---|---|---|---|
| Kato-Rellich / self-adjointness of $H_0$ on $H^2(\mathbb{R}^2;\mathbb{C}^2)$ and Birman-Schwinger equivalence | cited (`[RS78]`, `[Bir61]`, `[Sch61]`) | Standard unbounded operator and spectral theory outside Mathlib | ChatGPT (OpenAI) |
| Essential spectrum $\sigma_{\mathrm{ess}}(H(v)) = (-\infty, -D] \cup [D, \infty)$ and $E \le 0$ bound | new (uses cited Weyl theorem) | Plancherel + Young convolution estimate and Hilbert-Schmidt compactness on $L^2(\mathbb{R}^2)$ outside Mathlib | ChatGPT (OpenAI) |
| Partial-wave Hankel unitary reduction to radial channel operators $K_m(E)$ | new | Bessel Jacobi-Anger identity and Hankel unitary transform on $L^2((0,\infty), r\,dr)$ | ChatGPT (OpenAI) |
| Uniform Bessel remainder bounds $\|J_m(x)\| \le C x^2$ for $\|m\| \ge 2$ and Taylor bounds in $m \in \{-1, 0, +1\}$ | new | Contour/integral representation of $J_m$ outside Mathlib | ChatGPT (OpenAI) |
| Positive-band projection and uniform $O(1)$ threshold bound for $\|m\| \ge 2$ (including $m = -2$) | new | Hilbert-space Birman-Schwinger norm bound and Courant-Fischer min-max step | ChatGPT (OpenAI) |
| Asymptotic expansion $K_m(D-\varepsilon) = \frac{D M_2}{8}\ln(1/\varepsilon) e e^* + R_m + o(1/\ln(1/\varepsilon))$ for $m = \pm 1$ | new | Radial momentum integral remainder estimates with finite moments $M_0, M_2, M_4, M_6$ | ChatGPT (OpenAI) |
| Off-diagonal Hankel Green function $K_1(r, s)$ and Fubini representation $F_j(r)$ | new | Distributional Bessel identity $\int_0^\infty J_1(pr)J_1(ps) dp/p = K_1(r,s)$ outside Mathlib | ChatGPT (OpenAI) |
| Theorems 1.1, 1.2, and 1.3 (three-state count, algebraic vs. logarithmic rates, and Schur-complement splitting) | new | Assembly combining Hankel reduction, Schur complementation, and signed $T > 0$ | ChatGPT (OpenAI) |

Note: Five core analytic lemmas (`BilayerDot.hankel31_inner`, `BilayerDot.hankel31_outer`, `BilayerDot.weighted_split_pos`, `BilayerDot.doublet_second_order`, and `BilayerDot.uniform_compression`) are formally proved in Lean 4 (`lean/BilayerDot/Core.lean`) with zero `sorry` and standard axioms only, and matched against the statement-only file `lean/Challenge.lean`: Lean evaluates the polynomial Hankel recurrence from explicit $K_1$, proves weighted positivity assuming continuity and integrability of $U$, formalizes the conditional asymptotic subtraction assuming (4.3) and $d_- > d_+$, and proves the abstract inner-product compression inequality, while the Bessel transforms, operator expansion, Schur complementation (Lemmas 4.1 and 4.2), and spectral arguments remain in prose.

## Cross-Family Adversarial Priority Audit

- Auditor model family: ChatGPT (OpenAI)
- Adjacent works audited (proof bodies and intermediate estimates checked): `[MF06]` (`PRL 96 (2006) 086805`, `arXiv:cond-mat/0510237`), `[PVP07]` (`Nano Lett. 7 (2007) 946-949`, `arXiv:cond-mat/0703194`), `[MP08]` (`PRB 77 (2008) 115423`, `arXiv:0711.4446`), `[AZ06a]` (`Integral Equations Operator Theory 55 (2006) 189-231`, `doi:10.1007/s00020-005-1389-x`), `[AZ06b]` (`Integral Equations Operator Theory 55 (2006) 305-345`, `doi:10.1007/s00020-005-1390-4`), `[FLS16]` (`Anal. Math. Phys. 9 (2019) 1535-1546`, `arXiv:1612.05304`), and `[Cue19]` (`Ann. Henri Poincaré 20 (2019) 1501-1516`, `arXiv:1805.10648`).
- Scope note: Inspected proof bodies and intermediate estimates of the cited literature. Verified that `[MF06]` derives the chiral two-band Hamiltonian without weak-coupling potential splitting, `[PVP07]` and `[MP08]` study electrostatic confinement or quasibound states without Birman-Schwinger weak-coupling asymptotics, `[AZ06a, AZ06b]` treat scalar fourth-order operators $(-\Delta)^2 - v U$ without pseudospin structure or second-order splitting, and `[FLS16]` and `[Cue19]` prove non-embedded eigenvalue localization bounds in $L^q$ norms without the second-order doublet splitting or the off-diagonal Hankel kernel inequality $K_1 > K_3$.
- Verdict: CLEAR
