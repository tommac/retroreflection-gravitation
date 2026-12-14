#!/usr/bin/env python3
"""Standalone verification suite for:
Threshold escape retroreflection and the uniqueness of Newton's law of universal gravitation (v2.0.0).

Uses only the Python 3 standard library (fractions, math) with RuntimeError guards (immune
to python -O) so offline container replay in python:3.12.7-slim runs with zero external
dependencies.
"""
from fractions import Fraction
import math


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def poly_clean(p: dict) -> dict:
    return {k: v for k, v in p.items() if v != 0}


def poly_add(p: dict, q: dict, scale: Fraction = Fraction(1)) -> dict:
    out = dict(p)
    for k, v in q.items():
        out[k] = out.get(k, Fraction(0)) + scale * v
    return poly_clean(out)


def poly_mul(p: dict, q: dict) -> dict:
    out: dict = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            k = tuple(a + b for a, b in zip(k1, k2))
            out[k] = out.get(k, Fraction(0)) + v1 * v2
    return poly_clean(out)


def poly_var(n: int, idx: int) -> dict:
    e = [0] * n
    e[idx] = 1
    return {tuple(e): Fraction(1)}


def trig_reduce(p: dict) -> dict:
    """Reduce polynomial in Q[c, s, inv_r0] modulo s^2 == 1 - c^2 so every term has deg_s in {0, 1}."""
    cur = dict(p)
    while True:
        changed = False
        nxt: dict = {}
        for (ec, es, er), val in cur.items():
            if val == 0:
                continue
            if es >= 2:
                changed = True
                k_a = (ec, es - 2, er)
                k_b = (ec + 2, es - 2, er)
                nxt[k_a] = nxt.get(k_a, Fraction(0)) + val
                nxt[k_b] = nxt.get(k_b, Fraction(0)) - val
            else:
                k_keep = (ec, es, er)
                nxt[k_keep] = nxt.get(k_keep, Fraction(0)) + val
        cur = poly_clean(nxt)
        if not changed:
            return cur


def trig_deriv(p: dict, two_k: int) -> dict:
    """Apply d/d(theta) = (1/(2*k))*(-s * d/dc + c * d/ds) in Q[c, s, inv_r0]/(c^2 + s^2 - 1)."""
    out: dict = {}
    fac = Fraction(1, two_k)
    for (ec, es, er), val in p.items():
        if ec > 0:
            k1 = (ec - 1, es + 1, er)
            out[k1] = out.get(k1, Fraction(0)) - val * ec * fac
        if es > 0:
            k2 = (ec + 1, es - 1, er)
            out[k2] = out.get(k2, Fraction(0)) + val * es * fac
    return trig_reduce(out)


def rk4_step(rhs, state, h):
    k1 = rhs(state)
    s2 = [state[i] + 0.5 * h * k1[i] for i in range(4)]
    k2 = rhs(s2)
    s3 = [state[i] + 0.5 * h * k2[i] for i in range(4)]
    k3 = rhs(s3)
    s4 = [state[i] + h * k3[i] for i in range(4)]
    k4 = rhs(s4)
    return [state[i] + (h / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) for i in range(4)]


def simulate_threshold_launch(alpha: float, r0_val: float = 1.0, n_steps: int = 80000):
    """Integrate r'' = -alpha / r^(alpha+1) r_hat with E = 0 tangential launch at r0_val."""
    v0 = math.sqrt(2.0 * (r0_val ** (-alpha)))
    h_ang = r0_val * v0

    def rhs(st):
        xc, yc, vx, vy = st
        r = math.hypot(xc, yc)
        acc = -alpha / (r ** (alpha + 2.0))
        return [vx, vy, acc * xc, acc * yc]

    state = [r0_val, 0.0, 0.0, v0]
    t = 0.0
    crossings = []
    checkpoints = []
    targets = [10.0 ** (4.0 / alpha), 10.0 ** (6.0 / alpha), 10.0 ** (8.0 / alpha)]
    t_idx = 0
    escaped = False
    for _ in range(n_steps):
        r_cur = math.hypot(state[0], state[1])
        dt = 0.0003 * (r_cur ** (1.0 + 0.5 * alpha))
        nxt = rk4_step(rhs, state, dt)
        if t > 1e-3 and ((state[1] > 0.0 and nxt[1] <= 0.0) or (state[1] < 0.0 and nxt[1] >= 0.0)):
            lo, hi = 0.0, dt
            for _ in range(52):
                mid = 0.5 * (lo + hi)
                sm = rk4_step(rhs, state, mid)
                if (state[1] > 0.0 and sm[1] > 0.0) or (state[1] < 0.0 and sm[1] < 0.0):
                    lo = mid
                else:
                    hi = mid
            sc = rk4_step(rhs, state, 0.5 * (lo + hi))
            rc = math.hypot(sc[0], sc[1])
            rdot_c = (sc[0] * sc[2] + sc[1] * sc[3]) / rc
            wedge_c = 2.0 * h_ang * rdot_c
            crossings.append((rc, rdot_c, wedge_c))
        state = nxt
        t += dt
        r_now = math.hypot(state[0], state[1])
        while t_idx < len(targets) and r_now >= targets[t_idx]:
            checkpoints.append((state[0] / r_now, state[1] / r_now, r_now))
            t_idx += 1
        if r_now > targets[-1]:
            escaped = True
            break

    r_end = math.hypot(state[0], state[1])
    rhat_end = (state[0] / r_end, state[1] / r_end)

    # High-precision tanh-sinh quadrature (< 1e-12) for int_{r0}^oo dr / (r * sqrt((r/r0)^(2-alpha) - 1)):
    quad_val = 0.0
    ds = 0.005
    for j in range(-1200, 1201):
        sj = j * ds
        ch = math.cosh(sj)
        sh = math.sinh(sj)
        z = 0.5 * math.pi * sh
        if z > 350.0:
            continue
        ez = math.exp(z)
        ratio_pow = math.expm1((2.0 - alpha) * math.log1p(ez))
        if ratio_pow > 0.0:
            dr_over_r = (ez / (1.0 + ez)) * (0.5 * math.pi * ch) * ds
            quad_val += dr_over_r / math.sqrt(ratio_pow)

    return escaped, r_end, rhat_end, checkpoints, quad_val, math.pi / (2.0 - alpha), crossings


def main() -> None:
    # 1. Symbolic differential-ring Binet & zero-energy proof in Q[c, s, inv_r0]/(c^2 + s^2 - 1) for k = 1..12:
    c_var, s_var, inv_r0 = poly_var(3, 0), poly_var(3, 1), poly_var(3, 2)
    for k in range(1, 13):
        rho = {(2 * k, 0, 1): Fraction(1)}  # inv_r0 * c^(2k)
        drho = trig_deriv(rho, 2 * k)
        d2rho = trig_deriv(drho, 2 * k)
        binet_lhs = trig_reduce(poly_add(d2rho, rho))
        binet_rhs = {(2 * k - 2, 0, 1): Fraction(2 * k - 1, 2 * k)}
        check(binet_lhs == binet_rhs, f"Symbolic Binet identity failed at k = {k}")

        energy_lhs = trig_reduce(poly_add(poly_mul(drho, drho), poly_mul(rho, rho)))
        energy_rhs = {(4 * k - 2, 0, 2): Fraction(1)}
        check(energy_lhs == energy_rhs, f"Symbolic zero-energy identity failed at k = {k}")
    print("[PASS] 1. Symbolic differential-ring Binet & zero-energy identities in Q[c,s,r0^-1]/(c^2+s^2-1) verified (k=1..12).")

    # 2. Euler Beta integral & reciprocal finite-interval Abel inversion test to < 1e-12:
    beta_val = 0.0
    ds = 0.005
    for j in range(-1200, 1201):
        sj = j * ds
        z = 0.5 * math.pi * math.sinh(sj)
        if abs(z) > 350.0:
            continue
        beta_val += (0.5 * math.pi * math.cosh(sj) / math.cosh(z)) * ds
    check(abs(beta_val - math.pi) < 1e-12, f"Beta quadrature error >= 1e-12: {abs(beta_val - math.pi)}")

    #    Test reciprocal Abel inversion int_0^z H(y)/sqrt(z - y) dy == pi * int_0^z g(t) dt
    #    on a non-power-law polynomial-plus-root density g(t) = 3/sqrt(t) + 5*sqrt(t) + 7*t^(3/2),
    #    where H(y) = int_0^y g(t)/sqrt(y-t) dt = 3*pi + 5*(pi/2)*y + 7*(3*pi/8)*y^2:
    for z_val in (0.7, 2.3):
        abel_int = 0.0
        for j in range(-1000, 1001):
            sj = j * ds
            zz = 0.5 * math.pi * math.sinh(sj)
            if abs(zz) > 350.0:
                continue
            # tau in (0, 1): y = z_val * tau, z_val - y = z_val * (1 - tau)
            tau = 0.5 * (1.0 + math.tanh(zz))
            y_v = z_val * tau
            H_y = math.pi * (3.0 + 2.5 * y_v + (21.0 / 8.0) * y_v * y_v)
            # dy / sqrt(z - y) = sqrt(z_val) * d(tau)/sqrt(1 - tau); tau = 1/(1+e^-2zz), 1-tau = e^-zz/(2 cosh zz)
            # Use symmetric substitution y = z_val * sin^2(phi), phi in (0, pi/2): dy/sqrt(z - y) = 2*sqrt(z_val)*sin(phi) d(phi)
            phi = 0.25 * math.pi * (1.0 + math.tanh(zz))
            dphi = 0.25 * math.pi * (0.5 * math.pi * math.cosh(sj) / (math.cosh(zz) ** 2)) * ds
            y_p = z_val * (math.sin(phi) ** 2)
            H_p = math.pi * (3.0 + 2.5 * y_p + (21.0 / 8.0) * y_p * y_p)
            abel_int += H_p * 2.0 * math.sqrt(z_val) * math.sin(phi) * dphi
        exact_G = math.pi * (6.0 * (z_val**0.5) + (10.0 / 3.0) * (z_val**1.5) + (14.0 / 5.0) * (z_val**2.5))
        check(abs(abel_int - exact_G) < 1e-12, f"Non-constant Abel inversion test failed: {abs(abel_int - exact_G)}")
    print("[PASS] 2. Euler Beta integral and non-constant finite-interval Abel inversion verified to < 1e-12.")

    # 3. RK4 threshold-escape trajectories (verifying escape cutoff, asymptotic direction, crossing count,
    #    and planar transversality) plus Cotes r^-3 circular trapping:
    cases = [
        ("k=1 Newtonian (F ~ 1/r^2)", 1.0, 0, (-1.0, 0.0)),
        ("k=2 One-loop Maclaurin (F ~ 1/r^(5/2))", 1.5, 1, (1.0, 0.0)),
        ("k=3 Two-loop Maclaurin (F ~ 1/r^(8/3))", 5.0 / 3.0, 2, (-1.0, 0.0)),
        ("Non-retroreflecting (F ~ 1/r^(3/2))", 0.5, 0, (-0.5, 0.5 * math.sqrt(3.0))),
    ]
    for label, alpha, exp_cross, exp_dir in cases:
        escaped, r_end, rhat_end, cpts, q_val, ex_val, crossings = simulate_threshold_launch(alpha, n_steps=160000)
        check(abs(q_val - ex_val) < 1e-12, f"{label} sweep quadrature error >= 1e-12: {abs(q_val - ex_val)}")
        check(escaped and len(cpts) == 3, f"{label} failed to reach escape cutoff u(r) = 1e-8 (r_end={r_end})")
        check(len(crossings) == exp_cross, f"{label} crossing count {len(crossings)} != {exp_cross}")
        # Verify exact finite-radius Maclaurin unit vector at r_end to < 1e-7:
        th_mac = (2.0 / (2.0 - alpha)) * math.acos((1.0 / r_end) ** (0.5 * (2.0 - alpha)))
        mac_dir = (math.cos(th_mac), math.sin(th_mac))
        check(math.hypot(rhat_end[0] - mac_dir[0], rhat_end[1] - mac_dir[1]) < 1e-7,
              f"{label} finite-radius Maclaurin direction mismatch at r={r_end:.1e}")
        # Verify monotonic convergence of r_hat(r) -> r_hat(+oo) across checkpoints u(r) = 1e-4, 1e-6, 1e-8:
        d4 = math.hypot(cpts[0][0] - exp_dir[0], cpts[0][1] - exp_dir[1])
        d6 = math.hypot(cpts[1][0] - exp_dir[0], cpts[1][1] - exp_dir[1])
        d8 = math.hypot(cpts[2][0] - exp_dir[0], cpts[2][1] - exp_dir[1])
        check(0.0 < d8 < d6 < d4, f"{label} failed monotonic convergence toward asymptotic direction: {d4}, {d6}, {d8}")
        for idx_m, (rc, rdot_c, wedge_c) in enumerate(crossings):
            m_idx = idx_m + 1
            k_int = exp_cross + 1
            r_ex = (1.0 / math.cos(m_idx * math.pi / (2.0 * k_int))) ** (2 * k_int)
            check(abs(rc - r_ex) / r_ex < 1e-8, f"{label} double-point radius mismatch at m={m_idx}")
            check(rdot_c > 0.0 and wedge_c > 0.0, f"{label} planar transversality failed at m={m_idx}")

    # Cotes boundary F = G m1 m2 / r^3 (alpha = 2): finite work U < oo, circular trapping r(t) == r0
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
    check(max_dev < 1e-11, f"Cotes circular trapping deviation too large: {max_dev}")
    print("[PASS] 3. Sweep quadratures (< 1e-12), RK4 escape/directions/crossings/transversality, and Cotes trapping verified.")

    # 4. Symbolic physical two-body relative acceleration & mass-law sharpness in Q[G, m1, m2, rho]:
    #    Variables: (G, m1, m2, rho) where rho = 1/r:
    G_v, m1_v, m2_v, rho_v = [poly_var(4, i) for i in range(4)]
    rho2 = poly_mul(rho_v, rho_v)
    #    Nonreciprocal law F_{1<-2} = G * m1 * m2^2 * rho^2, F_{2<-1} = G * m2 * m1^2 * rho^2:
    F12 = poly_mul(G_v, poly_mul(m1_v, poly_mul(poly_mul(m2_v, m2_v), rho2)))
    F21 = poly_mul(G_v, poly_mul(m2_v, poly_mul(poly_mul(m1_v, m1_v), rho2)))
    check(F12 != F21, "Nonreciprocal forces unexpectedly equal")
    #    Weak equivalence: F12 / m1 = G * m2^2 * rho^2 has degree 0 in m1 (index 1):
    acc1 = poly_mul(G_v, poly_mul(poly_mul(m2_v, m2_v), rho2))
    acc2 = poly_mul(G_v, poly_mul(poly_mul(m1_v, m1_v), rho2))
    check(poly_mul(m1_v, acc1) == F12 and all(k[1] == 0 for k in acc1), "Weak equivalence check failed")
    #    Physical relative acceleration a(m1, m2, r) = F12/m1 + F21/m2 == G*(m1^2 + m2^2)*rho^2:
    a_rel = poly_add(acc1, acc2)
    a_exp = poly_mul(G_v, poly_mul(poly_add(poly_mul(m1_v, m1_v), poly_mul(m2_v, m2_v)), rho2))
    check(a_rel == a_exp, "Symbolic physical two-body relative acceleration failed")
    print("[PASS] 4. Symbolic Q[G, m1, m2, r^-1] physical two-body relative acceleration & mass-law sharpness verified.")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
