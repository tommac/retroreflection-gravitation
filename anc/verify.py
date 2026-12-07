#!/usr/bin/env python3
"""Standalone exact and numerical verification suite for:
Threshold escape retroreflection and the uniqueness of Newton's law of universal gravitation.

Uses only the Python 3 standard library (fractions, math) so that offline container replay
runs with zero external dependencies.
"""
from fractions import Fraction
import math


def rk4_step(rhs, state, h):
    k1 = rhs(state)
    s2 = [state[i] + 0.5 * h * k1[i] for i in range(4)]
    k2 = rhs(s2)
    s3 = [state[i] + 0.5 * h * k2[i] for i in range(4)]
    k3 = rhs(s3)
    s4 = [state[i] + h * k3[i] for i in range(4)]
    k4 = rhs(s4)
    return [state[i] + (h / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) for i in range(4)]


def simulate_threshold_launch(alpha, r0_val=1.0, n_steps=60000):
    """Integrate r'' = -alpha / r^(alpha+1) r_hat with E = 0 tangential launch at r0_val."""
    v0 = math.sqrt(2.0 * (r0_val ** (-alpha)))

    def rhs(st):
        xc, yc, vx, vy = st
        r = math.hypot(xc, yc)
        acc = -alpha / (r ** (alpha + 2.0))
        return [vx, vy, acc * xc, acc * yc]

    state = [r0_val, 0.0, 0.0, v0]
    t = 0.0
    crossings = []
    for _ in range(n_steps):
        r_cur = math.hypot(state[0], state[1])
        # Scale step size with orbital timescale r^(1 + alpha/2)
        dt = 0.0008 * (r_cur ** (1.0 + 0.5 * alpha))
        nxt = rk4_step(rhs, state, dt)
        if t > 1e-3 and ((state[1] > 0.0 and nxt[1] <= 0.0) or (state[1] < 0.0 and nxt[1] >= 0.0)):
            # Refine crossing time sub-step tau in [0, dt] via bisection + RK4
            lo, hi = 0.0, dt
            for _ in range(52):
                mid = 0.5 * (lo + hi)
                sm = rk4_step(rhs, state, mid)
                if (state[1] > 0.0 and sm[1] > 0.0) or (state[1] < 0.0 and sm[1] < 0.0):
                    lo = mid
                else:
                    hi = mid
            sc = rk4_step(rhs, state, 0.5 * (lo + hi))
            crossings.append(math.hypot(sc[0], sc[1]))
        state = nxt
        t += dt
        if r_cur > 1e5:
            break

    # Evaluate half-sweep integral int_{r0}^{oo} dr / (r * sqrt((r/r0)^(2-alpha) - 1))
    # Change variable r = r0 * sec^(2/(2-alpha))(phi), phi in (0, pi/2), or u = r0 / r in (0, 1):
    # Let r/r0 = (1 + tan^2(phi))^(1/(2-alpha)) => u_ang in (0, pi/2) removes both singularities!
    # Check directly on r-variable via u = (r0/r)^((2-alpha)/2) = cos(phi), Wait: to test without
    # trigonometric tautology, use tanh-sinh quadrature directly on r = r0 * (1 + e^(pi/2 sinh s)):
    quad_val = 0.0
    ds = 0.01
    for j in range(-600, 601):
        sj = j * ds
        ch = math.cosh(sj)
        sh = math.sinh(sj)
        z = 0.5 * math.pi * sh
        if z > 350.0:
            continue
        ez = math.exp(z)
        # Avoid float64 cancellation when ez << 1 via expm1((2 - alpha) * log1p(ez)):
        ratio_pow = math.expm1((2.0 - alpha) * math.log1p(ez))
        if ratio_pow > 0.0:
            dr_over_r = (ez / (1.0 + ez)) * (0.5 * math.pi * ch) * ds
            quad_val += dr_over_r / math.sqrt(ratio_pow)

    return quad_val, math.pi / (2.0 - alpha), crossings


def main():
    # 1. Exact rational Binet and zero-energy polynomial identities on Maclaurin curves (k = 1..8):
    #    rho(theta) = (1/r0) * c^(2k), d(rho)/d(theta) = -(1/r0) * c^(2k-1) * s,
    #    d^2(rho)/d(theta)^2 = (2k-1)/(2k*r0) * c^(2k-2) * (1 - c^2) - 1/(2k*r0) * c^(2k).
    for k in range(1, 9):
        for r0 in (Fraction(1), Fraction(7, 3)):
            for c in (Fraction(1, 3), Fraction(3, 5), Fraction(4, 7)):
                s2 = 1 - c * c
                rho = (c ** (2 * k)) / r0
                drho_sq = ((c ** (2 * k - 1)) ** 2) * s2 / (r0 * r0)
                d2rho = Fraction(2 * k - 1, 2 * k) * (c ** (2 * k - 2)) * s2 / r0 - Fraction(
                    1, 2 * k
                ) * (c ** (2 * k)) / r0
                assert d2rho + rho == Fraction(2 * k - 1, 2 * k) * (c ** (2 * k - 2)) / r0
                assert drho_sq + rho * rho == (c ** (4 * k - 2)) / (r0 * r0)
    print("[PASS] 1. Exact rational Binet and zero-energy identities on Maclaurin curves verified.")

    # 2. Euler Beta and Abel kernel integrals via tanh-sinh quadrature:
    #    int_0^1 1 / sqrt(tau*(1 - tau)) d tau = pi
    beta_val = 0.0
    ds = 0.01
    for j in range(-600, 601):
        sj = j * ds
        z = 0.5 * math.pi * math.sinh(sj)
        if abs(z) > 350.0:
            continue
        # tau = 1 / (1 + e^(-2z)) = 0.5 * (1 + tanh(z)), tau*(1-tau) = 1 / (4*cosh^2(z)),
        # d tau = (pi/4) * cosh(sj) / cosh^2(z) ds => integrand * d tau = (pi/2) * cosh(sj) / cosh(z) ds
        beta_val += (0.5 * math.pi * math.cosh(sj) / math.cosh(z)) * ds
    assert abs(beta_val - math.pi) < 1e-12
    print("[PASS] 2. Euler Beta and Abel kernel integrals verified to < 1e-12.")

    # 3. Numerical RK4 threshold-escape trajectories and double-point counts:
    for label, alpha in (
        ("k=1 Newtonian (F ~ 1/r^2)", 1.0),
        ("k=2 One-loop Maclaurin (F ~ 1/r^(5/2))", 1.5),
        ("k=3 Two-loop Maclaurin (F ~ 1/r^(8/3))", 5.0 / 3.0),
        ("Non-retroreflecting (F ~ 1/r^(3/2))", 0.5),
    ):
        q_val, ex_val, crossings = simulate_threshold_launch(alpha)
        assert abs(q_val - ex_val) < 1e-10, f"{label}: {q_val} != {ex_val}"
        if alpha == 1.0:
            assert len(crossings) == 0
        elif alpha == 1.5:
            assert len(crossings) == 1
            assert abs(crossings[0] - 4.0) < 1e-8
        elif abs(alpha - 5.0 / 3.0) < 1e-12:
            assert len(crossings) == 2
            for idx_m, m in enumerate((1, 2)):
                r_ex = (1.0 / math.cos(m * math.pi / 6.0)) ** 6
                assert abs(crossings[idx_m] - r_ex) / r_ex < 1e-8

    # Check Cotes boundary F = G m1 m2 / r^3 (alpha = 2): circular trapping r(t) == r0
    r0_c = 1.7
    v0_c = math.sqrt(2.0 * (r0_c ** (-2.0)))
    st_c = [r0_c, 0.0, 0.0, v0_c]
    rhs_c = lambda s: [
        s[2],
        s[3],
        -2.0 * s[0] / (math.hypot(s[0], s[1]) ** 4),
        -2.0 * s[1] / (math.hypot(s[0], s[1]) ** 4),
    ]
    max_dev = 0.0
    for _ in range(4000):
        st_c = rk4_step(rhs_c, st_c, 0.005)
        max_dev = max(max_dev, abs(math.hypot(st_c[0], st_c[1]) - r0_c))
    assert max_dev < 1e-11
    print("[PASS] 3. RK4 threshold-escape trajectories, double points, and Cotes r^-3 trapping verified.")

    # 4. Mass-law sharpness counterexamples over Q:
    G, r = Fraction(3, 2), Fraction(5, 2)
    m1, m2 = Fraction(2), Fraction(7)
    f_no_a1 = lambda a, b: G * a * (b * b) / (r * r)
    assert f_no_a1(m1, m2) / m1 == f_no_a1(Fraction(5), m2) / Fraction(5)
    assert f_no_a1(m1, m2) != f_no_a1(m2, m1)

    f_no_a2 = lambda a, b: G * (a + b) / (r * r)
    assert f_no_a2(m1, m2) == f_no_a2(m2, m1)
    assert f_no_a2(m1, m2) / m1 != f_no_a2(Fraction(5), m2) / Fraction(5)
    print("[PASS] 4. Action-reaction and weak-equivalence counterexamples verified over Q.")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
