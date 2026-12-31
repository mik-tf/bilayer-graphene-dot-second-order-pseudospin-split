# Signed Second-Order Pseudospin Logarithmic Splitting in a 2D Biased Bilayer Graphene Quantum Dot

Michaël Perreault, ORCID [0009-0003-0017-7658](https://orcid.org/0009-0003-0017-7658), Independent researcher.

Version 1.0.1, 2026-12-31. (DOI: [10.5281/zenodo.25840087](https://doi.org/10.5281/zenodo.25840087))

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25840087.svg)](https://doi.org/10.5281/zenodo.25840087)

For the two-dimensional chiral biased bilayer graphene quantum dot $H(v) = \sigma_x(\partial_x^2 - \partial_y^2) + 2\sigma_y\partial_x\partial_y + D\sigma_z - v U(r) I_2$ ($D > 0$, single valley and spin, nonzero bounded nonnegative radial $U \ge 0$ satisfying $\int_0^\infty (1 + r^6) U(r) r\,dr < \infty$), the research paper establishes the weak-coupling three-state count near $+D$, the common leading logarithmic rate for $m = \pm 1$, and the unconditional signed second-order pseudospin splitting showing that $m = -1$ binds strictly deeper than $m = +1$.

## Main results

- **Exact three-state weak-coupling count (`Theorem 1.1`).** For every $D > 0$ (without parameter tuning) and all sufficiently small $v > 0$, gap eigenvalues in $(-D, D)$ exist solely near $+D$ ($\varepsilon_m = D - E_m > 0$) and only in the three angular channels $m \in \{-1, 0, +1\}$ (each simple), while every $|m| \ge 2$ (including $m = -2$ despite lower spinor order $m + 2 = 0$) has a strictly positive threshold $v_c(m) > 0$.
- **Algebraic vs. degenerate leading logarithmic rate (`Theorem 1.2`).** With $c = 1/(2D)$ and radial moments $M_j = \int_0^\infty r^{j+1} U(r)\,dr$, as $v \to 0^+$ the central channel obeys $\sqrt{\varepsilon_0}/v \to \pi M_0 / (4\sqrt{c})$, while the doublet $m = \pm 1$ shares the identical leading logarithmic asymptotics $v \ln(1/\varepsilon_{\pm 1}) \to 8/(D M_2)$.
- **Unconditional signed second-order pseudospin splitting (`Theorem 1.3`).** Schur complementation of the Birman-Schwinger operator on $Q = I - e e^*$ ($e = (r\sqrt{U}, 0)^T/\sqrt{M_2}$) yields
  $$v \ln\left(\frac{\varepsilon_-}{\varepsilon_+}\right) = \frac{8 T}{D M_2^2} v^2 + o(v^2) \qquad (v \to 0^+), \qquad T = \int_0^\infty r U(r)\bigl(F_1(r)^2 - F_3(r)^2\bigr)\,dr > 0,$$
  where $F_j(r) = \int_0^\infty K_j(r, s) s^2 U(s)\,ds$ and the exact off-diagonal Hankel kernels $K_1(r, s) = \frac{1}{2}\min(r, s)/\max(r, s)$ and $K_3(r, s) = \mathbf{1}_{s < r}\frac{s}{2r}(1 - s^2/r^2)$ satisfy $0 \le K_3(r, s) < K_1(r, s)$ pointwise on $(0, \infty)^2$. Consequently $T > 0$ unconditionally, and $m = -1$ is strictly more deeply bound than $m = +1$ for all sufficiently small $v > 0$.

Higher coupling thresholds, four-band Mexican-hat corrections, and non-radial or sign-indefinite potentials lie outside the scope of the research paper.

## Contents

| Path | What it is |
|:--|:--|
| `paper.md`, `bilayer-graphene-dot-second-order-pseudospin-split.pdf` | the research paper |
| `intro/intro.md`, `intro/intro.pdf` | a plain-language introduction |
| `lean/` | Lean 4 formalization on Mathlib v4.36.0 (`lean/Challenge.lean` + `lean/BilayerDot/`) |
| `code/` | pure-NumPy/mpmath verification, symbolic check, and figure scripts |
| `figures/` | the two figures, as PDF and PNG |
| `results/` | verification logs, Lean build log, and checksums |
| `PROVENANCE.md` | provenance, unformalized-prose inventory, and priority audit |

## Verification

```
pip install -r code/requirements.txt
make exact      # exact rational identity check (stdlib only)
make check      # pure-NumPy/mpmath verification suite
make symbolic   # SymPy symbolic kernel and resolvent check
make figures    # redraws the figures
make pdf        # needs pandoc and xelatex (via mdtexpdf)
make lean       # needs elan; verifies lean/Challenge.lean and lean/BilayerDot/
```

The Lean 4 development builds with zero `sorry` and standard axioms only, formalizing the Hankel kernel integral identities in both radial regimes, unconditional positivity of the weighted radial splitting integral $T > 0$, second-order doublet splitting asymptotics, and uniform orthogonal-complement compression. The Hilbert-space Birman-Schwinger reduction and remainder estimates are proved analytically in the research paper and checked numerically in `code/verify_bilayer_dot.py`.

## Cite as

Michaël Perreault, *Signed Second-Order Pseudospin Logarithmic Splitting in a 2D Biased Bilayer Graphene Quantum Dot*, research paper, version 1.0.1, 2026. See `CITATION.cff`.

## Licenses

The text and figures are licensed under CC BY 4.0 (`LICENSE-paper.md`). The code and the Lean project are licensed under the MIT License (`LICENSE`).
