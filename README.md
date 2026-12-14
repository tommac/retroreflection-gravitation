# Threshold escape retroreflection and the conditional uniqueness of Newton's law of universal gravitation

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25206186.svg)](https://doi.org/10.5281/zenodo.25206186)

## Abstract

Classical central-force uniqueness theorems—notably Bertrand's closed-orbit theorem (1873) on perturbations of a nonempty stable circular-orbit family, Gurzadyan's three-dimensional exterior spherical-mass theorem (1985), and Wilkins's $d$-dimensional extension (1986)—leave an extraneous Hookean branch $F \propto r$, whereas source-free radial Gauss flux yields $F \propto r^{1-d}$ and gives $r^{-2}$ only in dimension $d = 3$. We solve a dimension-independent ($d \ge 2$) all-radii central-force inverse problem at the zero-energy escape threshold without power-law ans\"atze, shell integrations, or closed-orbit hypotheses. For a two-body system in $\mathbb{R}^d$ ($d \ge 2$) governed by continuous, radially locally Lipschitz attractive central forces of magnitude $F(m_1, m_2, r)$ with relative acceleration $a(m_1, m_2, r) = F(m_1, m_2, r)/m_1 + F(m_2, m_1, r)/m_2$ and finite threshold work $\mathcal{U}(m_1, m_2, r) = \int_r^\infty a(m_1, m_2, s)\,ds < \infty$, we prove via Picard–Lindel\"of circular-orbit exclusion, continuity of the half-sweep angle $r_0 \mapsto \Theta_+(r_0)$, and reciprocal finite-interval Abel inversion that—without prescribing any crossing count in advance—action–reaction \textup{(A1)}, weak equivalence \textup{(A2)}, and all-radii tangential threshold escape ($v_0 = \sqrt{2\mathcal{U}(m_1, m_2, r_0)}$, $r_0 > 0$) along retroreflecting trajectories $\hat{r}(+\infty) = \hat{r}(-\infty)$ hold if and only if there exist a unique integer $k \ge 1$ and constant $G > 0$ such that $F(m_1, m_2, r) = G m_1 m_2 / r^{3 - 1/k}$, with planar Maclaurin orbits $r(\theta) = r_0 \sec^{2k}(\theta / 2k)$ having $k - 1$ planar-transverse double points (velocity determinant $2 h \dot{r}/r > 0$). Consequently, assuming \textup{(A1)}, \textup{(A2)}, and finite threshold work \textup{(A3a)}, injective all-radii threshold retroreflection ($k = 1$) holds if and only if $F(m_1, m_2, r) = G m_1 m_2 / r^2$. Six explicit force laws establish the stage-by-stage hierarchical sharpness of these hypotheses.

## What was done

- Dimension-independent all-radii threshold escape classification and conditional Newtonian characterization (Theorem 1 & Corollary 1): formulating the two-body relative ODE r'' = -a(m_1, m_2, |r|) r/|r| via a(m_1, m_2, r) = F(m_1, m_2, r)/m_1 + F(m_2, m_1, r)/m_2 and finite threshold work U(m_1, m_2, r) = int_r^infty a(m_1, m_2, s) ds < infty in R^d (d >= 2), proves without prescribing a crossing count in advance that action-reaction (A1), weak equivalence (A2), and all-radii tangential threshold escape with asymptotic retroreflection r_hat(+infty) = r_hat(-infty) hold if and only if F(m_1, m_2, r) = G m_1 m_2 / r^(3 - 1/k) for a unique integer k >= 1 and constant G > 0, with planar Maclaurin orbits r(theta) = r_0 sec^(2k)(theta / 2k) and k - 1 planar-transverse double points (determinant 2 h r_dot / r > 0); under (A1), (A2), and (A3a), injectivity selects Newton's inverse-square law k = 1.
- Sweep continuity, non-circular crossing equivalence, and real-parameter Abel inversion (Sections 2-3): deduces W'(r) > 0 for W(r) = r^2 u(r) via Picard-Lindelof circular-orbit exclusion, proves continuity of the half-sweep r_0 |-> Theta_+(r_0) so all-radii retroreflection forces a common integer multiple k*pi by connectedness, proves the crossing-count and 2 h r_dot / r planar-transversality equivalence independently of (A3d), inverts constant half-sweep nu*pi for all real nu > 0, and compares threshold optical radius sqrt(W(r)) against positive-energy scattering inversion and compactly supported Eaton refractive retroreflectors.
- Hierarchical stage-by-stage sharpness across six force laws (Theorem 2): separates non-momentum-conserving nonreciprocal two-body Kepler parabolas F = G m_1 m_2^2 / r^2 (dropping (A1)), reciprocal additive-mass Kepler parabolas F = G(m_1 + m_2) / r^2 (dropping (A2)), infinite-work Hooke oscillators (failing (A3a)), finite-work circularly trapped Cotes r^(-3) orbits (failing (A3b)), injective non-retroreflecting r^(-3/2) escape (failing (A3c)), and one-loop k = 2 retroreflection (failing injectivity).

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (11 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) checking symbolic differential-ring Binet and zero-energy polynomial identities in Q[c, s, r_0^-1]/(c^2 + s^2 - 1), symbolic Q[G, m_1, m_2, m_1', r^-1] checks for both mass-law counterexamples, < 10^(-12) inner and outer Abel/Beta quadratures, and 3-level step-refined variable-step RK4 diagnostics including direct Cartesian vs 2 h r_dot / r crossing determinants (with exact k = 2 det = 0.25 regression check), large-radius IEEE-754 cancellation conditioning, and T = 20 Cotes circular trapping. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026retrogravitation,
  author = {Maciejewski, Tom},
  title  = {Threshold escape retroreflection and the conditional uniqueness of {Newton}'s law of universal gravitation},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.25206186},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
