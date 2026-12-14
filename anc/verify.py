#!/usr/bin/env python3
"""Standalone verification suite for:
Threshold escape retroreflection and conditional uniqueness of Newton's law of universal gravitation (v3.0.0).

Uses only the Python 3 standard library (fractions, math, platform, sys) with RuntimeError
guards (immune to python -O) so offline container replay in python:3.12.7-slim runs with
zero external dependencies.
"""
from fractions import Fraction
import math
import platform
import sys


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


def sweep_quadrature(alpha: float) -> float:
    """Tanh-sinh quadrature for int_{r0}^oo dr / (r * sqrt((r/r0)^(2-alpha) - 1))."""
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
    return quad_val


def simulate_threshold_launch(alpha: float, r0_val: float = 1.0, step_coeff: float = 0.0003, max_steps: int = 800000):
    """Radius-scaled variable-step RK4 for r'' = -alpha / r^(alpha+1) r_hat with E = 0 launch at r0_val."""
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
    max_e_drift = 0.0
    max_h_drift = 0.0
    max_h_cond = 0.0
    steps_taken = 0

    for _ in range(max_steps):
        r_cur = math.hypot(state[0], state[1])
        dt = step_coeff * (r_cur ** (1.0 + 0.5 * alpha))
        nxt = rk4_step(rhs, state, dt)
        steps_taken += 1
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
            # Direct Cartesian determinant between r'(+tau_m) = (vx, vy) and time-reflected r'(-tau_m) = (-vx, vy):
            vx_c, vy_c = sc[2], sc[3]
            det_cart = vx_c * vy_c - vy_c * (-vx_c)
            h_num_c = sc[0] * vy_c - sc[1] * vx_c
            det_polar_num = 2.0 * h_num_c * rdot_c / rc
            det_polar_init = 2.0 * h_ang * rdot_c / rc
            crossings.append((rc, rdot_c, det_cart, det_polar_num, det_polar_init))
        state = nxt
        t += dt
        r_now = math.hypot(state[0], state[1])
        e_now = 0.5 * (state[2] * state[2] + state[3] * state[3]) - (r_now ** (-alpha))
        h_now = state[0] * state[3] - state[1] * state[2]
        h_scale = abs(state[0] * state[3]) + abs(state[1] * state[2]) + h_ang
        max_e_drift = max(max_e_drift, abs(e_now))
        max_h_drift = max(max_h_drift, abs(h_now - h_ang))
        max_h_cond = max(max_h_cond, abs(h_now - h_ang) / h_scale)
        while t_idx < len(targets) and r_now >= targets[t_idx]:
            checkpoints.append((state[0] / r_now, state[1] / r_now, r_now))
            t_idx += 1
        if r_now > targets[-1]:
            escaped = True
            break

    r_end = math.hypot(state[0], state[1])
    rhat_end = (state[0] / r_end, state[1] / r_end)
    return {
        "escaped": escaped,
        "steps": steps_taken,
        "r_end": r_end,
        "rhat_end": rhat_end,
        "checkpoints": checkpoints,
        "crossings": crossings,
        "max_e_drift": max_e_drift,
        "max_h_drift": max_h_drift,
        "max_h_cond": max_h_cond,
    }


def main() -> None:
    print(f"Environment: Python {sys.version.split()[0]} on {platform.platform()}")

    # 1. Symbolic differential-ring Binet & zero-energy proof in Q[c, s, inv_r0]/(c^2 + s^2 - 1) for k = 1..12:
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

    # 2. Euler Beta integral & independent inner + outer finite-interval Abel transform checks (< 1e-12):
    beta_val = 0.0
    ds = 0.005
    for j in range(-1200, 1201):
        sj = j * ds
        z = 0.5 * math.pi * math.sinh(sj)
        if abs(z) > 350.0:
            continue
        beta_val += (0.5 * math.pi * math.cosh(sj) / math.cosh(z)) * ds
    beta_err = abs(beta_val - math.pi)
    check(beta_err < 1e-12, f"Beta quadrature error >= 1e-12: {beta_err}")

    #    Non-power-law density g(t) = 3/sqrt(t) + 5*sqrt(t) + 7*t^(3/2):
    #    (a) Independently evaluate inner integral H(y) = int_0^y g(t)/sqrt(y - t) dt via t = y*sin^2(phi);
    #    (b) Evaluate outer Abel composition int_0^z H(y)/sqrt(z - y) dy == pi * int_0^z g(t) dt via y = z*sin^2(phi):
    max_inner_err = 0.0
    max_outer_err = 0.0
    for y_test in (0.4, 1.1, 2.3):
        inner_num = 0.0
        for j in range(-1000, 1001):
            sj = j * ds
            zz = 0.5 * math.pi * math.sinh(sj)
            if abs(zz) > 350.0:
                continue
            phi = 0.25 * math.pi * (1.0 + math.tanh(zz))
            dphi = 0.25 * math.pi * (0.5 * math.pi * math.cosh(sj) / (math.cosh(zz) ** 2)) * ds
            s_phi = math.sin(phi)
            if s_phi <= 0.0:
                continue
            # g(y*sin^2(phi)) * 2*sqrt(y)*sin(phi) = 6 + 10*y*sin^2(phi) + 14*y^2*sin^4(phi):
            s2 = s_phi * s_phi
            inner_num += (6.0 + 10.0 * y_test * s2 + 14.0 * (y_test ** 2) * s2 * s2) * dphi
        inner_exact = math.pi * (3.0 + 2.5 * y_test + (21.0 / 8.0) * y_test * y_test)
        max_inner_err = max(max_inner_err, abs(inner_num - inner_exact))

    for z_val in (0.7, 2.3):
        abel_int = 0.0
        for j in range(-1000, 1001):
            sj = j * ds
            zz = 0.5 * math.pi * math.sinh(sj)
            if abs(zz) > 350.0:
                continue
            phi = 0.25 * math.pi * (1.0 + math.tanh(zz))
            dphi = 0.25 * math.pi * (0.5 * math.pi * math.cosh(sj) / (math.cosh(zz) ** 2)) * ds
            y_p = z_val * (math.sin(phi) ** 2)
            H_p = math.pi * (3.0 + 2.5 * y_p + (21.0 / 8.0) * y_p * y_p)
            abel_int += H_p * 2.0 * math.sqrt(z_val) * math.sin(phi) * dphi
        exact_G = math.pi * (6.0 * (z_val ** 0.5) + (10.0 / 3.0) * (z_val ** 1.5) + (14.0 / 5.0) * (z_val ** 2.5))
        max_outer_err = max(max_outer_err, abs(abel_int - exact_G))

    check(max_inner_err < 1e-12 and max_outer_err < 1e-12,
          f"Abel transform check failed: inner={max_inner_err}, outer={max_outer_err}")
    print(f"[PASS] 2. Beta & Abel transforms: |Beta_err|={beta_err:.2e}, |inner_err|={max_inner_err:.2e}, |outer_err|={max_outer_err:.2e}.")

    # 3. Radius-scaled variable-step RK4 threshold-escape diagnostics across three step coefficients
    #    (c_step in {1.2e-3, 6.0e-4, 3.0e-4}), direct Cartesian vs polar 2*h*rdot/r crossing determinant,
    #    exact k=2 det=0.25 regression check, and bounded-time Cotes r^-3 circular trapping (T = 20):
    cases = [
        ("k=1 Newtonian (F~r^-2)", 1.0, 0, (-1.0, 0.0)),
        ("k=2 One-loop (F~r^-5/2)", 1.5, 1, (1.0, 0.0)),
        ("k=3 Two-loop (F~r^-8/3)", 5.0 / 3.0, 2, (-1.0, 0.0)),
        ("Open non-retro (F~r^-3/2)", 0.5, 0, (-0.5, 0.5 * math.sqrt(3.0))),
    ]
    step_coeffs = (1.2e-3, 6.0e-4, 3.0e-4)

    for label, alpha, exp_cross, exp_dir in cases:
        q_val = sweep_quadrature(alpha)
        ex_val = math.pi / (2.0 - alpha)
        q_err = abs(q_val - ex_val)
        check(q_err < 1e-12, f"{label} sweep quadrature error >= 1e-12: {q_err}")

        mac_errs = []
        e_drifts = []
        h_drifts = []
        h_conds = []
        finest = None
        for scf in step_coeffs:
            res = simulate_threshold_launch(alpha, step_coeff=scf)
            check(res["escaped"] and len(res["checkpoints"]) == 3,
                  f"{label} (c_step={scf}) failed to reach cutoff u(r)=1e-8")
            check(len(res["crossings"]) == exp_cross,
                  f"{label} (c_step={scf}) crossing count {len(res['crossings'])} != {exp_cross}")
            r_end = res["r_end"]
            rhat_end = res["rhat_end"]
            # Use atan2(sqrt(r^(2-alpha) - 1), 1) to avoid catastrophic cancellation at r_end = 1e16 (alpha = 0.5):
            th_mac = (2.0 / (2.0 - alpha)) * math.atan2(math.sqrt(math.expm1((2.0 - alpha) * math.log(r_end))), 1.0)
            mac_dir = (math.cos(th_mac), math.sin(th_mac))
            mac_err = math.hypot(rhat_end[0] - mac_dir[0], rhat_end[1] - mac_dir[1])
            mac_errs.append(mac_err)
            e_drifts.append(res["max_e_drift"])
            h_drifts.append(res["max_h_drift"])
            h_conds.append(res["max_h_cond"])
            finest = res

        cpts = finest["checkpoints"]
        d4 = math.hypot(cpts[0][0] - exp_dir[0], cpts[0][1] - exp_dir[1])
        d6 = math.hypot(cpts[1][0] - exp_dir[0], cpts[1][1] - exp_dir[1])
        d8 = math.hypot(cpts[2][0] - exp_dir[0], cpts[2][1] - exp_dir[1])
        check(0.0 < d8 < d6 < d4, f"{label} failed checkpoint convergence: {d4}, {d6}, {d8}")
        check(mac_errs[2] < 1e-7 and (mac_errs[2] < mac_errs[1] < mac_errs[0] or mac_errs[2] < 1e-10),
              f"{label} failed Maclaurin direction refinement: mac_errs={mac_errs}")
        # Conditioned angular-momentum residual |x*vy - y*vx - h|/(|x*vy| + |y*vx| + h) accounts for O(r^(1-alpha/2)*eps)
        # subtraction cancellation at large radius (reaching ~10^12 * eps_mach at r_end = 10^16 for alpha = 0.5):
        check(e_drifts[2] < 1e-13 and h_conds[2] < 1e-13 and e_drifts[2] <= e_drifts[0],
              f"{label} invariant drift exceeded tolerance: dE={e_drifts}, dh_cond={h_conds}")

        print(
            f"  {label}: r_end={finest['r_end']:.2e}, |sweep_err|={q_err:.2e}, "
            f"asym_res=({d4:.2e},{d6:.2e},{d8:.2e}), "
            f"mac_res={[f'{x:.2e}' for x in mac_errs]}, "
            f"|dE|_max={[f'{x:.2e}' for x in e_drifts]}, "
            f"|dh|_abs={h_drifts[-1]:.2e}, |dh|_cond={h_conds[-1]:.2e}"
        )

        for idx_m, (rc, rdot_c, det_cart, det_p_num, det_p_init) in enumerate(finest["crossings"]):
            m_idx = idx_m + 1
            k_int = exp_cross + 1
            r_ex = (1.0 / math.cos(m_idx * math.pi / (2.0 * k_int))) ** (2 * k_int)
            r_rel_err = abs(rc - r_ex) / r_ex
            # Exact analytical value of 2*h*rdot(tau_m)/r(tau_m) at r0 = 1, v0 = sqrt(2), h = sqrt(2):
            # rdot(tau_m) = sqrt(2*r_ex^(-alpha) - 2/r_ex^2), det_ex = 2*sqrt(2)*rdot/r_ex:
            rdot_ex = math.sqrt(2.0 * (r_ex ** (-alpha)) - 2.0 / (r_ex * r_ex))
            det_ex = 2.0 * math.sqrt(2.0) * rdot_ex / r_ex
            check(r_rel_err < 1e-10, f"{label} crossing radius rel err {r_rel_err} >= 1e-10")
            check(rdot_c > 0.0 and det_cart > 0.0, f"{label} transversality failed at m={m_idx}")
            # Cartesian determinant must equal 2*h_num*rdot_c/rc (NOT 2*h*rdot_c without 1/rc):
            check(abs(det_cart - det_p_num) < 1e-13,
                  f"{label} Cartesian vs polar 2*h*rdot/r mismatch: {det_cart} vs {det_p_num}")
            check(abs(det_cart - det_p_init) / det_ex < 1e-10,
                  f"{label} det_cart vs initial-h polar formula mismatch: {det_cart} vs {det_p_init}")
            check(abs(det_cart - det_ex) / det_ex < 1e-10,
                  f"{label} det_cart vs analytical determinant {det_ex} mismatch: {det_cart}")
            if k_int == 2 and m_idx == 1:
                # Regression check at k=2, r_c = 4*r0: exact det is 1/4 = 0.25 (buggy 2*h*rdot would give 1.0):
                check(abs(r_ex - 4.0) < 1e-14 and abs(det_ex - 0.25) < 1e-14 and abs(det_cart - 0.25) < 1e-10,
                      f"k=2 r=4 regression determinant failed: det_cart={det_cart}")
            print(
                f"    crossing m={m_idx}: r_c={rc:.10f} (rel_err={r_rel_err:.2e}), "
                f"det_cart={det_cart:.10f}, 2h*rdot/r={det_p_num:.10f} (exact={det_ex:.10f})"
            )

    # Bounded-time Cotes r^-3 circular trapping check over T = 20.0 at dt = 0.005 and dt = 0.0025:
    r0_c = 1.7
    v0_c = math.sqrt(2.0 * (r0_c ** (-2.0)))
    rhs_c = lambda s: [
        s[2],
        s[3],
        -2.0 * s[0] / (math.hypot(s[0], s[1]) ** 4),
        -2.0 * s[1] / (math.hypot(s[0], s[1]) ** 4),
    ]
    cotes_drifts = []
    for dt_c, n_c in ((0.005, 4000), (0.0025, 8000)):
        st_c = [r0_c, 0.0, 0.0, v0_c]
        max_dev = 0.0
        for _ in range(n_c):
            st_c = rk4_step(rhs_c, st_c, dt_c)
            max_dev = max(max_dev, abs(math.hypot(st_c[0], st_c[1]) - r0_c))
        cotes_drifts.append(max_dev)
    check(cotes_drifts[1] < cotes_drifts[0] < 1e-11, f"Cotes bounded-time trapping drift too large: {cotes_drifts}")
    print(f"  Cotes r^-3 bounded-time circle check (T=20.0): max|r(t)-r0| = {cotes_drifts[0]:.2e} (dt=5e-3), {cotes_drifts[1]:.2e} (dt=2.5e-3)")
    print("[PASS] 3. Sweep quadratures, variable-step RK4 refinement, 2h*rdot/r crossing determinants, and Cotes T=20 check verified.")

    # 4. Symbolic physical two-body relative acceleration & both mass-law counterexamples in Q[G, m1, m2, m1p, rho]:
    #    Variables: (G, m1, m2, m1p, rho) where rho = 1/r:
    G_v, m1_v, m2_v, m1p_v, rho_v = [poly_var(5, i) for i in range(5)]
    rho2 = poly_mul(rho_v, rho_v)

    #    (a) Theorem 2(1) nonreciprocal law F_{1<-2} = G * m1 * m2^2 * rho^2, F_{2<-1} = G * m2 * m1^2 * rho^2:
    F12_nr = poly_mul(G_v, poly_mul(m1_v, poly_mul(poly_mul(m2_v, m2_v), rho2)))
    F21_nr = poly_mul(G_v, poly_mul(m2_v, poly_mul(poly_mul(m1_v, m1_v), rho2)))
    check(F12_nr != F21_nr, "Nonreciprocal forces unexpectedly equal")
    acc1_nr = poly_mul(G_v, poly_mul(poly_mul(m2_v, m2_v), rho2))
    acc2_nr = poly_mul(G_v, poly_mul(poly_mul(m1_v, m1_v), rho2))
    check(poly_mul(m1_v, acc1_nr) == F12_nr and all(k[1] == 0 for k in acc1_nr),
          "Weak equivalence check on F = G m1 m2^2 r^-2 failed")
    check(poly_mul(m2_v, acc2_nr) == F21_nr and all(k[2] == 0 for k in acc2_nr),
          "Ordered second-body force-to-acceleration check failed")
    a_rel_nr = poly_add(acc1_nr, acc2_nr)
    a_exp_nr = poly_mul(G_v, poly_mul(poly_add(poly_mul(m1_v, m1_v), poly_mul(m2_v, m2_v)), rho2))
    check(a_rel_nr == a_exp_nr, "Symbolic nonreciprocal relative acceleration failed")

    #    (b) Theorem 2(2) reciprocal non-bilinear law F(m1, m2, r) = G * (m1 + m2) * rho^2:
    #        Clear positive denominator m1 * m2 > 0 in Q[G, m1, m2, m1p, rho]:
    m_sum = poly_add(m1_v, m2_v)
    F12_add = poly_mul(G_v, poly_mul(m_sum, rho2))
    F21_add = poly_mul(G_v, poly_mul(poly_add(m2_v, m1_v), rho2))
    check(F12_add == F21_add, "Reciprocal additive-mass law failed (A1)")
    #        Failure of weak equivalence (A2): m1' * F(m1, m2, r) - m1 * F(m1', m2, r) == G * m2 * (m1' - m1) * rho^2 != 0:
    F1p2_add = poly_mul(G_v, poly_mul(poly_add(m1p_v, m2_v), rho2))
    wep_diff = poly_add(poly_mul(m1p_v, F12_add), poly_mul(m1_v, F1p2_add), scale=Fraction(-1))
    wep_exp = poly_mul(G_v, poly_mul(m2_v, poly_mul(poly_add(m1p_v, m1_v, scale=Fraction(-1)), rho2)))
    check(wep_diff == wep_exp and len(wep_diff) > 0, "Additive-mass failure of (A2) check failed")
    #        Cleared-denominator two-body relative acceleration: m1*m2*a_rel = m2*F12 + m1*F21 == G*(m1 + m2)^2 * rho^2:
    cleared_arel = poly_add(poly_mul(m2_v, F12_add), poly_mul(m1_v, F21_add))
    cleared_aexp = poly_mul(G_v, poly_mul(poly_mul(m_sum, m_sum), rho2))
    check(cleared_arel == cleared_aexp, "Additive-mass two-body relative acceleration identity failed")

    print("[PASS] 4. Symbolic Q[G, m1, m2, m1', r^-1] checks for both mass-law counterexamples (Thm 2(1)-(2)) verified.")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
