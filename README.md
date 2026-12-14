# Threshold escape retroreflection and the uniqueness of Newton's law of universal gravitation

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25181325.svg)](https://doi.org/10.5281/zenodo.25181325)

## Abstract

Classical central-force uniqueness theorems, notably Bertrand's closed-orbit theorem (1873) and Gurzadyan's exterior spherical-shell theorem (1985), leave an extraneous Hookean oscillator branch $F \propto r$, whereas Gauss's divergence law and Newton's interior shell theorem yield $F \propto r^{1-d}$ and give $r^{-2}$ only in dimension $d = 3$. We solve a dimension-independent ($d \ge 2$) all-radii central-force inverse problem at the zero-energy escape threshold without power-law ans\"atze, shell integrations, or closed-orbit hypotheses. For an isolated two-body system in $\mathbb{R}^d$ ($d \ge 2$) governed by continuous, radially locally Lipschitz attractive forces of magnitude $F(m_1, m_2, r)$ with physical relative acceleration $a(m_1, m_2, r) = F(m_1, m_2, r)/m_1 + F(m_2, m_1, r)/m_2$ and finite relative threshold work $\mathcal{U}(m_1, m_2, r) = \int_r^\infty a(m_1, m_2, s)\,ds < \infty$, we prove via Picard–Lindel\"of circular-orbit exclusion and reciprocal finite-interval Abel inversion that action–reaction, weak equivalence, and all-radii tangential threshold escape ($v_0 = \sqrt{2\mathcal{U}(m_1, m_2, r_0)}$, $r_0 > 0$) along retroreflecting trajectories $\hat{r}(+\infty) = \hat{r}(-\infty)$ with fixed self-intersection count $k - 1$ ($k \in \mathbb{Z}_{\ge 1}$) hold if and only if $F(m_1, m_2, r) = G m_1 m_2 / r^{3 - 1/k}$, with planar Maclaurin orbits $r(\theta) = r_0 \sec^{2k}(\theta / 2k)$. In particular, simple all-radii threshold retroreflection ($k = 1$) uniquely forces $F(m_1, m_2, r) = G m_1 m_2 / r^2$. Six explicit force laws establish the hierarchical sharpness of action–reaction, weak equivalence, finite threshold work, escape, retroreflection, and injectivity.

## What was done

- Dimension-independent all-radii threshold escape characterization of universal gravitation (Theorem 1): formulating the actual two-body relative ODE r'' = -a(m_1, m_2, |r|) r/|r| via a(m_1, m_2, r) = F(m_1, m_2, r)/m_1 + F(m_2, m_1, r)/m_2 and threshold work U_rel(m_1, m_2, r) = int_r^infty a(m_1, m_2, s) ds < infty in R^d (d >= 2), proves that action-reaction, weak equivalence, and all-radii tangential threshold escape with asymptotic retroreflection r_hat(+infty) = r_hat(-infty) and k - 1 self-intersection points hold if and only if F(m_1, m_2, r) = G m_1 m_2 / r^(3 - 1/k) (with k - 1 planar-transverse double points in span{e_1, e_2}), isolating Newton's inverse-square law at k = 1.
- Non-perturbative Picard-Lindelof monotonicity, real-parameter Abel inversion, and Jacobi-Maupertuis optical-radius comparison (Sections 2-4): proves W'(r) > 0 for W(r) = r^2 u(r) via Intermediate Value and circular-orbit uniqueness arguments, isolates constant-half-sweep reciprocal Abel inversion for all real nu > 0, and compares threshold optical radius r sqrt(u(r)) = sqrt(W(r)) against Firsov scattering and compactly supported retroreflecting gradient-index lenses.
- Hierarchical six-row hypothesis sharpness (Theorem 2): separates physical nonreciprocal two-body Kepler parabolas (dropping action-reaction at the true relative threshold speed v_0^2 = 2 G(m_1^2 + m_2^2)/r_0), non-proportional mass coupling (dropping weak equivalence), infinite-work Hooke oscillators (failing finite threshold work), finite-work circularly trapped Cotes r^(-3) orbits (satisfying finite work while failing escape), injective non-retroreflecting r^(-3/2) escape (proved directly via nu = 2/3 time reparametrization), and one-loop k = 2 retroreflection.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (9 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) checking symbolic differential-ring Binet and zero-energy polynomial identities in Q[c, s]/(c^2 + s^2 - 1), symbolic physical two-body relative threshold laws in Q[G, m_1, m_2, rho], < 10^(-12) tanh-sinh Beta/Abel and reciprocal-inversion quadratures, and RK4 escape-cutoff, asymptotic-angle, crossing-count, and planar-transversality checks. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026retrogravitation,
  author = {Maciejewski, Tom},
  title  = {Threshold escape retroreflection and the uniqueness of {Newton}'s law of universal gravitation},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.25181325},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
