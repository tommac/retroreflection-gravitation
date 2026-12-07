# Threshold escape retroreflection and the uniqueness of Newton's law of universal gravitation

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24911919.svg)](https://doi.org/10.5281/zenodo.24911919)

## Abstract

Classical uniqueness theorems for central forces, notably Bertrand's closed-orbit theorem (1873) and Gurzadyan's exterior spherical-shell theorem (1985), do not isolate Newtonian gravitation uniquely, admitting an extraneous Hookean oscillator branch $F \propto r$; conversely, Gauss's divergence law and Newton's interior shell theorem yield $F \propto r^{1-d}$ and give $r^{-2}$ only in spatial dimension $d = 3$. We establish an exact, dimension-independent ($d \ge 2$) dynamical rigidity theorem at the zero-energy escape threshold $E = 0$ that simultaneously derives the bilinear mass coupling $G m_1 m_2$ and the inverse-square law $1/r^2$ without perturbative expansions, power-law ans\"atze, shell integrations, Laplace–Runge–Lenz invariants, or closed-orbit hypotheses. For any continuous, radially locally Lipschitz attractive two-body central force $F(m_1, m_2, r)$ in $\mathbb{R}^d$ ($d \ge 2$) obeying action–reaction and the weak equivalence principle, we prove via Intermediate Value and Picard–Lindel\"of monotonicity arguments coupled with a finite-interval Abel integral inversion that every tangential zero-energy launch escapes to infinity along a retroreflecting trajectory, $\hat{\mathbf{r}}(+\infty) = \hat{\mathbf{r}}(-\infty)$, with fixed self-intersection count $k - 1$ ($k \in \mathbb{Z}_{\ge 1}$) if and only if $F(m_1, m_2, r) = G m_1 m_2 / r^{3 - 1/k}$, with Maclaurin trajectories $r(\theta) = r_0 \sec^{2k}(\theta / 2k)$. In particular, simple threshold retroreflection ($k = 1$) uniquely forces Newton's law $F(m_1, m_2, r) = G m_1 m_2 / r^2$. Explicit analytic counterexamples establish the independence of each axiom.

## What was done

- Dimension-independent threshold escape characterization of universal gravitation (Theorem 1): for any continuous, radially locally Lipschitz attractive two-body central force F(m_1, m_2, r) in R^d (d >= 2) obeying action-reaction and weak equivalence, every tangential zero-energy launch escapes to infinity with asymptotic retroreflection r_hat(+infty) = r_hat(-infty) and exactly k - 1 self-intersections if and only if F(m_1, m_2, r) = G m_1 m_2 / r^(3 - 1/k), isolating Newton's inverse-square law at k = 1 without Hooke's-law degeneracy or d = 3 shell assumptions.
- Non-perturbative Picard-Lindelof monotonicity and reciprocal Abel integral inversion (Sections 2-3): proves strict monotonicity of W(r) = r^2 u(r) via Intermediate Value and uniqueness arguments, quantizes the half-sweep angle to k pi, and inverts the nonlinear sweep integral explicitly via Euler's Beta integral.
- Complete independence of all five hypotheses and the r^(-3) Cotes spiral boundary (Theorem 2 & Remark 8): constructs explicit force laws violating each axiom individually while satisfying the remaining four, and demonstrates circular threshold trapping at the k -> infty limit F = G m_1 m_2 / r^3.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (10 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; ~1 second) checking exact rational Binet and zero-energy identities on Maclaurin curves, tanh-sinh Beta and Abel integrals, RK4 threshold-escape double-point counts, Cotes circular trapping, and mass-law counterexamples. |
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
  doi    = {10.5281/zenodo.24911919},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
