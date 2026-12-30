#!/usr/bin/env python3
"""Independent from-scratch physical-space ODE, linearized eigenpair,
and radii-polynomial verifier in python-flint (flint.arb).

Zero imports from cap/ solver code.
The physical-space residuals are sampled diagnostics at 20 off-node points per
case. They are reported and tested for finiteness, not against a threshold.
Reads only serialized JSON data (panels.json, center.json, *_cap_certificate.json).
"""

import argparse
from fractions import Fraction
import json
import math
import random
import time
from pathlib import Path

import flint
from flint import arb, arb_poly

flint.ctx.prec = 160  # ~48 decimal digits

BASE = Path(__file__).resolve().parent.parent / "cap"


def omega0(X: arb) -> arb:
    return X / (arb(1) + arb(4) * X * X) ** (arb(5) / arb(8))


class PiecewisePolyField:
    """Independently loads piecewise polynomial panels from JSON."""

    def __init__(self, center_path: Path, panels_path: Path, is_eigen: bool = False):
        self.meta = json.loads(center_path.read_text())
        self.L = int(self.meta["L"])
        self.U = int(self.meta["U"])
        self.rate = int(self.meta["rate"])
        self.degree = int(self.meta["degree"])
        self.J = int(self.meta["J"])
        self.is_eigen = is_eigen

        raw_panels = json.loads(panels_path.read_text())
        assert len(raw_panels) == self.J
        self.panels = [
            [arb_poly([arb(c) for c in p]) for p in row] for row in raw_panels
        ]

        self.step = arb(1) / arb(self.rate)
        self.q = self.step.exp()
        self.h = (self.q - arb(1)) / arb(2)
        self.m = arb(1) + self.h
        self.X_edges = [(arb(self.L) + arb(j) / arb(self.rate)).exp() for j in range(self.J + 1)]
        self.X0 = self.X_edges[0]

        if not is_eigen:
            self.c_bar = arb(self.meta["c"])
            self.Pscale = self.X0 / self.panels[0][1](arb(-1))
        else:
            self.mu_bar = arb(self.meta["mu"])
            self.zshift = arb(1) - self.panels[0][1](arb(-1))

    def _locate(self, X: arb):
        s = X.log()
        j = int(math.floor((float(s.mid()) - self.L) * self.rate))
        j = max(0, min(self.J - 1, j))
        while j + 1 < self.J and X > self.X_edges[j + 1]:
            j += 1
        while j > 0 and X < self.X_edges[j]:
            j -= 1
        Xj = self.X_edges[j]
        z = (X / Xj - self.m) / self.h
        return j, Xj, z

    def eval_all(self, X: arb):
        """Evaluate (val0, val1, val2) and their physical d/dX derivatives at X > 0."""
        j, Xj, z = self._locate(X)
        p0, p1, p2 = self.panels[j]
        inv_Xjh = arb(1) / (Xj * self.h)
        vals = (p0(z), p1(z), p2(z))
        dvals = (p0.derivative()(z) * inv_Xjh, p1.derivative()(z) * inv_Xjh, p2.derivative()(z) * inv_Xjh)
        return vals, dvals

    def eval_first_component_at(self, X: arb) -> arb:
        """Evaluate W(X) or f(X) for any X > 0 (including origin linear ext & zero tail)."""
        if X <= self.X0:
            return self.panels[0][0](arb(-1)) * (X / self.X0)
        if X >= self.X_edges[-1]:
            return arb(0)
        j, Xj, z = self._locate(X)
        return self.panels[j][0](z)

    def compute_exact_ell(self) -> arb:
        """Independently compute ell(g) = (4/pi) int_0^infty g(y)/y dy directly from poly coeffs."""
        total = self.panels[0][0](arb(-1))
        with flint.ctx.workprec(400):
            m = self.m
            h = self.h
            ratio = h / m
            I = []
            for k in range(self.degree + 1):
                s = arb(0)
                r_pow = arb(1)
                for r in range(180):
                    if (k + r) % 2 == 0:
                        s += r_pow * (arb(2) / arb(k + r + 1))
                    r_pow *= -ratio
                I.append((h / m) * s)
        for j in range(self.J):
            coeffs = self.panels[j][0].coeffs()
            panel_int = arb(0)
            for k, ck in enumerate(coeffs):
                panel_int += ck * I[k]
            total += panel_int
        return (arb(4) / arb.pi()) * total

    def _build_gl_nodes(self, order=16):
        """Compute Gauss-Legendre nodes and weights on [-1, 1] in high-prec arb (from scratch)."""
        if hasattr(self, "_gl_cache") and order in self._gl_cache:
            return self._gl_cache[order]
        with flint.ctx.workprec(400):
            p_prev = arb_poly([arb(1)])
            p_curr = arb_poly([arb(0), arb(1)])
            for k in range(2, order + 1):
                p_next = (arb(2 * k - 1) * arb_poly([arb(0), arb(1)]) * p_curr - arb(k - 1) * p_prev) * (arb(1) / arb(k))
                p_prev, p_curr = p_curr, p_next
            dp = p_curr.derivative()
            nodes = []
            weights = []
            for i in range(order):
                x = arb(math.cos(math.pi * (i + 0.75) / (order + 0.5)))
                for _ in range(15):
                    x = (x - p_curr(x) / dp(x)).mid()
                assert abs(p_curr(x)) < arb("1e-90")
                w = arb(2) / ((arb(1) - x * x) * dp(x) ** 2)
                assert x.is_finite() and w.is_finite()
                nodes.append(x)
                weights.append(w)
        if not hasattr(self, "_gl_cache"):
            self._gl_cache = {}
        self._gl_cache[order] = (nodes, weights)
        return nodes, weights

    def compute_U_physical(self, X: arb) -> arb:
        """Independently compute physical-space U_g(X) = -(1/pi) int_0^infty g(y) log|(X+y)/(X-y)| dy
        directly from g(y) polynomials, without using stored V_poly or u_poly.
        """
        j_target, _, _ = self._locate(X)
        gl32_nodes, gl32_weights = self._build_gl_nodes(32)
        gl16_nodes, gl16_weights = self._build_gl_nodes(16)
        gl6_nodes, gl6_weights = self._build_gl_nodes(6)

        def log_kernel(y: arb) -> arb:
            """Exact log|(X+y)/(X-y)| = 2*atanh(min(y/X, X/y)), cancellation-free."""
            if y < X:
                return arb(2) * (y / X).atanh()
            return arb(2) * (X / y).atanh()

        def integrate_sing_subinterval(p0, Xj, z_sing, z_other):
            """Integrate p0(z) * log_kernel(Xj*(m+h*z)) using quartic clustering."""
            dz = z_other - z_sing
            sign_dz = abs(dz)
            acc = arb(0)
            for zn, wn in zip(gl32_nodes, gl32_weights):
                s = (arb(1) + zn) / arb(2)
                ds = arb(1) / arb(2)
                s3 = s * s * s
                s4 = s3 * s
                z_val = z_sing + dz * s4
                y = Xj * (self.m + self.h * z_val)
                acc += wn * ds * (arb(4) * s3 * sign_dz) * p0(z_val) * log_kernel(y)
            return acc

        total = arb(0)

        # 1. Origin linear piece [0, X0]
        g0 = self.panels[0][0](arb(-1))
        for zn, wn in zip(gl16_nodes, gl16_weights):
            y = self.X0 * (arb(1) + zn) / arb(2)
            gy = g0 * (y / self.X0)
            total += wn * (self.X0 / arb(2)) * gy * log_kernel(y)

        # 2. All J panels
        for j in range(self.J):
            Xj = self.X_edges[j]
            p0 = self.panels[j][0]
            dist = abs(j - j_target)
            if dist == 0:
                u_minus = (X / Xj - self.m) / self.h
                I_left = integrate_sing_subinterval(p0, Xj, u_minus, arb(-1))
                I_right = integrate_sing_subinterval(p0, Xj, u_minus, arb(1))
                total += (Xj * self.h) * (I_left + I_right)
            elif dist == 1:
                if j < j_target:
                    I_val = integrate_sing_subinterval(p0, Xj, arb(1), arb(-1))
                else:
                    I_val = integrate_sing_subinterval(p0, Xj, arb(-1), arb(1))
                total += (Xj * self.h) * I_val
            elif dist <= 15:
                acc = arb(0)
                for zn, wn in zip(gl32_nodes, gl32_weights):
                    y = Xj * (self.m + self.h * zn)
                    acc += wn * p0(zn) * log_kernel(y)
                total += (Xj * self.h) * acc
            elif dist <= 40:
                acc = arb(0)
                for zn, wn in zip(gl16_nodes, gl16_weights):
                    y = Xj * (self.m + self.h * zn)
                    acc += wn * p0(zn) * log_kernel(y)
                total += (Xj * self.h) * acc
            else:
                acc = arb(0)
                for zn, wn in zip(gl6_nodes, gl6_weights):
                    y = Xj * (self.m + self.h * zn)
                    acc += wn * p0(zn) * log_kernel(y)
                total += (Xj * self.h) * acc

        res = -total / arb.pi()
        assert res.is_finite(), f"Non-finite U_physical at X={X}: {res}"
        return res


def run_profile_physical_checks(branch: str, rng: random.Random):
    print(f"\n================ PROFILE PHYSICAL-SPACE CHECK: {branch.upper()} ================")
    prof = PiecewisePolyField(BASE / branch / "center.json", BASE / branch / "panels.json", is_eigen=False)
    ell_W = prof.compute_exact_ell()
    c_from_ell = arb(-2) + ell_W
    print(f"  Independent ell(W)-2 = {c_from_ell.str(22)}")
    print(f"  Serialized c_bar     = {prof.c_bar.str(22)}")
    print(f"  |diff(c)|            = {abs(c_from_ell - prof.c_bar).abs_upper().str(6)}")

    min_W_over_om = arb(1e9)
    neg_count = 0
    for k in range(500):
        s_test = prof.L + (prof.U - 0.1 - prof.L) * (k + 0.37) / 500.0
        X_test = arb(s_test).exp()
        val = prof.eval_first_component_at(X_test)
        if not (val > arb(0)):
            neg_count += 1
        ratio = (val / omega0(X_test)).lower()
        if ratio < min_W_over_om:
            min_W_over_om = ratio
    print(f"  Positivity scan (500 pts on (e^{prof.L}, e^{prof.U-0.1})): neg_count={neg_count}, min(W/omega0)={min_W_over_om.str(8)}")
    assert neg_count == 0

    test_Xs = []
    for lo, hi, cnt in [(0.005, 0.5, 5), (0.5, 5.0, 6), (5.0, 30.0, 5), (30.0, 100.0, 4)]:
        for _ in range(cnt):
            s_val = rng.uniform(math.log(lo), math.log(hi))
            test_Xs.append(arb(f"{math.exp(s_val):.12f}"))

    max_u_diff = arb(0)
    max_r1_rel = arb(0)
    max_r2_rel = arb(0)
    c = c_from_ell
    for X in test_Xs:
        (W, P, V_stored), (W_X, P_X, _) = prof.eval_all(X)
        assert W > arb(0), f"W <= 0 at X={X}"
        U_ind = prof.compute_U_physical(X)
        U_stored = X * (V_stored - c)
        u_diff = (abs(U_ind - U_stored) / X).abs_upper()
        assert u_diff.is_finite()
        if u_diff > max_u_diff:
            max_u_diff = u_diff

        Theta = X * prof.Pscale * P
        Theta_X = prof.Pscale * (P + X * P_X)

        R1 = W + (c * X + U_ind) * W_X - Theta_X
        R2 = (c * X + U_ind) * Theta_X - (c - arb(2)) * Theta
        r1_rel = (abs(R1) / omega0(X)).abs_upper()
        r2_rel = (abs(R2) / (abs(Theta) + omega0(X))).abs_upper()
        assert r1_rel.is_finite() and r2_rel.is_finite()
        if r1_rel > max_r1_rel:
            max_r1_rel = r1_rel
        if r2_rel > max_r2_rel:
            max_r2_rel = r2_rel

    print(f"  Sampled diagnostics, 20 off-node pts X in (0, 100):")
    print(f"    max |U_ind - U_stored|/X       = {max_u_diff.abs_upper().str(6)}")
    print(f"    max |R1_ODE| / omega0(X)       = {max_r1_rel.abs_upper().str(6)}")
    print(f"    max |R2_ODE| / (|Theta|+om0)   = {max_r2_rel.abs_upper().str(6)}")
    return prof, {
        "c_ind": c_from_ell.str(20),
        "c_diff": float(abs(c_from_ell - prof.c_bar).abs_upper()),
        "max_u_diff_over_X": float(max_u_diff.abs_upper()),
        "max_R1_rel": float(max_r1_rel.abs_upper()),
        "max_R2_rel": float(max_r2_rel.abs_upper()),
        "neg_count": neg_count,
    }


def run_eigen_physical_checks(label: str, prof: PiecewisePolyField, rng: random.Random):
    print(f"\n================ EIGENPAIR PHYSICAL-SPACE CHECK: {label} ================")
    eig = PiecewisePolyField(BASE / label / "center.json", BASE / label / "panels.json", is_eigen=True)
    lam = eig.compute_exact_ell()
    print(f"  Independent ell(f) = {lam.str(22)}")
    print(f"  Serialized mu_bar  = {eig.mu_bar.str(22)}")
    print(f"  |diff(lam)|        = {abs(lam - eig.mu_bar).abs_upper().str(6)}")

    max_f_over_om = arb(0)
    prev_sign = 0
    zero_crossings = []
    f_samples_for_indep = []
    for k in range(2000):
        s_test = -10.0 + 20.0 * k / 2000.0
        X_test = arb(s_test).exp()
        fv = eig.eval_first_component_at(X_test)
        om = omega0(X_test)
        ratio = (abs(fv) / om).abs_upper()
        if ratio > max_f_over_om:
            max_f_over_om = ratio
        f_float = float(fv.mid())
        if k % 10 == 0:
            f_samples_for_indep.append(f_float / float(om.mid()))
        sgn = 1 if f_float > 1e-18 else (-1 if f_float < -1e-18 else 0)
        if sgn != 0:
            if prev_sign != 0 and sgn != prev_sign:
                zero_crossings.append(math.exp(s_test))
            prev_sign = sgn
    print(f"  ||f||_X (sampled) = {max_f_over_om.str(8)} (nontrivial), zero crossings on X>0: {len(zero_crossings)} at {[round(z, 4) for z in zero_crossings[:10]]}")

    test_Xs = []
    for lo, hi, cnt in [(0.005, 0.5, 5), (0.5, 5.0, 6), (5.0, 30.0, 5), (30.0, 100.0, 4)]:
        for _ in range(cnt):
            s_val = rng.uniform(math.log(lo), math.log(hi))
            test_Xs.append(arb(f"{math.exp(s_val):.12f}"))

    c = prof.c_bar
    max_uf_diff = arb(0)
    max_e1_rel = arb(0)
    max_e2_rel = arb(0)

    for X in test_Xs:
        (W, P, V_stored), (W_X, P_X, _) = prof.eval_all(X)
        (f, z_raw, u_stored), (f_X, z_X, _) = eig.eval_all(X)
        z_val = z_raw + eig.zshift

        U_W = prof.compute_U_physical(X)
        U_f = eig.compute_U_physical(X)
        uf_diff = (abs(U_f - X * u_stored) / X).abs_upper()
        assert uf_diff.is_finite()
        if uf_diff > max_uf_diff:
            max_uf_diff = uf_diff

        Theta = X * prof.Pscale * P
        Theta_X = prof.Pscale * (P + X * P_X)

        Phi = Theta * z_val
        Phi_X = Theta_X * z_val + Theta * z_X

        E1 = (-f - (c * X + U_W) * f_X - U_f * W_X + Phi_X) - lam * f
        E2 = ((c - arb(2)) * Phi - (c * X + U_W) * Phi_X - U_f * Theta_X) - lam * Phi

        e1_rel = (abs(E1) / (max_f_over_om * omega0(X))).abs_upper()
        e2_rel = (abs(E2) / (abs(Phi) + abs(Theta) + omega0(X))).abs_upper()
        assert e1_rel.is_finite() and e2_rel.is_finite()
        if e1_rel > max_e1_rel:
            max_e1_rel = e1_rel
        if e2_rel > max_e2_rel:
            max_e2_rel = e2_rel

    print(f"  Sampled diagnostics, 20 off-node pts X in (0, 100):")
    print(f"    max |U_f_ind - U_f_stored|/X   = {max_uf_diff.abs_upper().str(6)}")
    print(f"    max |E1_lin| / (||f||*om0)     = {max_e1_rel.abs_upper().str(6)}")
    print(f"    max |E2_lin| / (|Phi|+|Th|+om) = {max_e2_rel.abs_upper().str(6)}")
    return {
        "lam_ind": lam.str(20),
        "lam_diff": float(abs(lam - eig.mu_bar).abs_upper()),
        "norm_X": float(max_f_over_om.abs_upper()),
        "zero_crossings": len(zero_crossings),
        "zero_locs": [round(z, 5) for z in zero_crossings],
        "max_uf_diff_over_X": float(max_uf_diff.abs_upper()),
        "max_E1_rel": float(max_e1_rel.abs_upper()),
        "max_E2_rel": float(max_e2_rel.abs_upper()),
        "samples": f_samples_for_indep,
    }


def check_all_radii_polys_and_neg_controls():
    print("\n================ INDEPENDENT RADII POLYNOMIAL & NEGATIVE CONTROLS ================")
    certs = {
        "B1_prof": BASE / "b1" / "b1_cap_certificate.json",
        "B2_prof": BASE / "b2_cap_certificate.json",
        "B3_prof": BASE / "b3_cap_certificate.json",
        "B1_eig": BASE / "b1_eigen_cap_certificate.json",
        "B2_1_eig": BASE / "b2_1_eigen_cap_certificate.json",
        "B2_2_eig": BASE / "b2_2_eigen_cap_certificate.json",
        "B3_1_eig": BASE / "b3_1_eigen_cap_certificate.json",
    }
    loaded = {k: json.loads(p.read_text()) for k, p in certs.items()}

    def eval_radii(d):
        Y0 = arb(d["Y0"]).upper()
        Z0 = arb(d["Z0"]).upper()
        Z1_sum = Z0 + sum(arb(v).upper() for v in d["Z1_components"].values())
        Z1_rep = arb(d["Z1_total"]).upper()
        assert Z1_rep >= Z1_sum or abs(Z1_rep - Z1_sum) < arb("1e-21")
        Z1 = max(Z1_sum, Z1_rep)
        Z2 = arb(d["Z2"]).upper()
        r0 = arb(d["r0"])
        rs = arb(d["r_star"])
        p_r0 = Y0 + (Z1 - arb(1)) * r0 + Z2 * r0 * r0
        p_rs = Y0 + (Z1 - arb(1)) * rs + Z2 * rs * rs
        lip_r0 = Z1 + Z2 * r0
        lip_rs = Z1 + Z2 * rs
        return Y0, Z1, Z2, r0, rs, p_r0, p_rs, lip_r0, lip_rs

    for name, d in loaded.items():
        Y0, Z1, Z2, r0, rs, p_r0, p_rs, lip_r0, lip_rs = eval_radii(d)
        ok_r0 = bool(p_r0 < arb(0) and lip_r0 < arb(1) and r0 <= rs)
        ok_rs = bool(p_rs < arb(0) and lip_rs < arb(1))
        print(f"  {name:10s}: Z1={Z1.str(8):11s} p(r0)={p_r0.upper().str(8):13s} p(r*)={p_rs.upper().str(8):13s} lip(r*)={lip_rs.upper().str(7)} OK=({ok_r0},{ok_rs})")
        assert ok_r0 and ok_rs, f"Radii poly failed for {name}"

        if "profile_r0" in d:
            br = d["branch"]
            base_cert = loaded[f"{br}_prof"]
            pr = Fraction(d["profile_r0"])
            base_r0 = Fraction(base_cert["r0"])
            assert pr >= base_r0, f"profile_r0 {pr} < base r0 {base_r0}"
            assert d["profile_c_enclosure"] == base_cert["c_enclosure"]
            c_lo_q, c_hi_q = Fraction(base_cert["c_enclosure"][0]), Fraction(base_cert["c_enclosure"][1])
            l_lo_q, l_hi_q = Fraction(d["lambda_real_enclosure"][0]), Fraction(d["lambda_real_enclosure"][1])
            assert l_lo_q > 0 and l_hi_q < 1
            syms = {
                "0": (Fraction(0), Fraction(0)),
                "c/2-1": (c_lo_q / 2 - 1, c_hi_q / 2 - 1),
                "c-2": (c_lo_q - 2, c_hi_q - 2),
                "1": (Fraction(1), Fraction(1)),
                "c": (c_lo_q, c_hi_q),
            }
            min_gap = Fraction(100)
            for sname, (s_lo, s_hi) in syms.items():
                gap = max(l_lo_q - s_hi, s_lo - l_hi_q)
                rep_gap = Fraction(d["symmetry_gap_lower"][sname])
                assert gap > 0 and gap >= rep_gap, f"Sym gap failed {name} {sname}: {float(gap)} vs {float(rep_gap)}"
                if gap < min_gap:
                    min_gap = gap
            print(f"    -> Profile linkage r_p={pr} >= r0({br})={base_r0} OK; min sym gap = {float(min_gap):.8f} OK")

    l1_lo = arb(loaded["B2_1_eig"]["lambda_real_enclosure"][0])
    l2_hi = arb(loaded["B2_2_eig"]["lambda_real_enclosure"][1])
    b2_gap = l1_lo - l2_hi
    print(f"  B2 eigenpair gap (lam1_lo - lam2_hi) = {b2_gap.str(10)} > 0.347166: {bool(b2_gap > arb('0.347166'))}")
    assert b2_gap > arb("0.347166")

    print("  --- Negative Controls ---")
    neg_passed = 0
    d1 = json.loads(json.dumps(loaded["B1_eig"]))
    d1["Y0"] = str(float(d1["Y0"]) * 10)
    _, _, _, _, _, p_r0, _, _, _ = eval_radii(d1)
    assert not (p_r0 < arb(0)), "NEG-1 should fail"
    print(f"  [NEG-1] B1_eig 10x Y0 -> p(r0)={p_r0.upper().str(6)} > 0 (REJECTED)")
    neg_passed += 1

    pr_bad = arb("6.33e-11")
    base_r0_b3 = arb(loaded["B3_prof"]["r0"])
    assert not (pr_bad >= base_r0_b3), "NEG-2 should fail"
    print(f"  [NEG-2] B3_1_eig profile_r0=6.33e-11 < r0(B3)={base_r0_b3.str(10)} (REJECTED)")
    neg_passed += 1

    c2_int = arb(loaded["B2_prof"]["c_enclosure"][0]).union(arb(loaded["B2_prof"]["c_enclosure"][1]))
    l_bad = arb("0.2867648422").union(arb("0.2867648423"))
    assert not ((l_bad - (c2_int - arb(2))).abs_lower() > arb(0)), "NEG-3 should fail"
    print("  [NEG-3] B2_2 lambda overlapping c-2 -> abs_lower == 0 (REJECTED)")
    neg_passed += 1

    d4 = json.loads(json.dumps(loaded["B2_2_eig"]))
    d4["Z1_total"] = "1.001"
    _, _, _, _, _, p_r0_bad, _, lip_bad, _ = eval_radii(d4)
    assert not (p_r0_bad < arb(0) and lip_bad < arb(1)), "NEG-4 should fail"
    print(f"  [NEG-4] B2_2_eig Z1=1.001 -> p(r0)={p_r0_bad.upper().str(6)} > 0 (REJECTED)")
    neg_passed += 1

    d5 = json.loads(json.dumps(loaded["B3_prof"]))
    d5["r_star"] = "2e-8"
    _, _, _, _, _, _, p_rs_bad, _, lip_rs_bad = eval_radii(d5)
    assert not (p_rs_bad < arb(0) and lip_rs_bad < arb(1)), "NEG-5 should fail"
    print(f"  [NEG-5] B3_prof r*=2e-8 -> p(r*)={p_rs_bad.upper().str(6)} > 0, lip={lip_rs_bad.upper().str(6)} > 1 (REJECTED)")
    neg_passed += 1

    print(f"  All {neg_passed}/5 negative controls REJECTED as expected.")


def main():
    parser = argparse.ArgumentParser(description="Independent physical-space ODE and eigenpair verifier")
    parser.add_argument("--out", type=Path, default=None, help="Optional JSON summary output path")
    args = parser.parse_args()

    t0 = time.perf_counter()
    rng = random.Random(20261229)

    results = {}
    profs = {}
    for br in ("b1", "b2", "b3"):
        p, res = run_profile_physical_checks(br, rng)
        profs[br] = p
        results[br] = res

    eig_results = {}
    for label, br in [("eigen_b1", "b1"), ("eigen_b2_1", "b2"), ("eigen_b2_2", "b2"), ("eigen_b3_1", "b3")]:
        eig_results[label] = run_eigen_physical_checks(label, profs[br], rng)

    s1 = eig_results["eigen_b2_1"]["samples"]
    s2 = eig_results["eigen_b2_2"]["samples"]
    dot12 = sum(a * b for a, b in zip(s1, s2))
    n1 = math.sqrt(sum(a * a for a in s1))
    n2 = math.sqrt(sum(b * b for b in s2))
    cos_sim = dot12 / (n1 * n2)
    angle_deg = math.degrees(math.acos(max(-1.0, min(1.0, abs(cos_sim)))))
    print("\n================ B2 EIGENFUNCTION LINEAR INDEPENDENCE ================")
    print(f"  B2 mode 1 zero crossings: {eig_results['eigen_b2_1']['zero_crossings']} at {eig_results['eigen_b2_1']['zero_locs']}")
    print(f"  B2 mode 2 zero crossings: {eig_results['eigen_b2_2']['zero_crossings']} at {eig_results['eigen_b2_2']['zero_locs']}")
    print(f"  Weighted L2 cosine similarity |cos(f1, f2)| = {abs(cos_sim):.6f} (angle = {angle_deg:.2f} deg)")
    assert abs(cos_sim) < 0.99, "B2 eigenfunctions not clearly distinct"

    check_all_radii_polys_and_neg_controls()

    elapsed = time.perf_counter() - t0
    print(f"\nALL INDEPENDENT PHYSICAL-SPACE & RADII-POLYNOMIAL CHECKS PASSED in {elapsed:.2f}s.")
    for k in eig_results:
        del eig_results[k]["samples"]
    if args.out is not None:
        out = {
            "profiles": results,
            "eigenpairs": eig_results,
            "b2_cos_sim": abs(cos_sim),
            "b2_angle_deg": angle_deg,
            "elapsed_sec": elapsed,
        }
        args.out.write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
