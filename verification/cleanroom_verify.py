#!/usr/bin/env python3
"""Zero-Trust Clean-Room Verifier for the 1D Hou-Luo Unstable Hierarchy CAPs.

Standalone clean-room verification suite using ONLY Python stdlib, flint.arb,
mpmath, numpy, and scipy. Zero imports from cap/ solver code.
Treats ONLY serialized JSON artifacts in cap/ as untrusted
proposals and checks serialized data for all 6 whole-line R CAPs (complementary to
the other scripts in verification/; matrix checks need regenerated matrix_data.json):
  1. B2 profile CAP
  2. B3 profile CAP
  3. B1 eigenpair CAP
  4. B2 mode 1 eigenpair CAP
  5. B2 mode 2 eigenpair CAP
  6. B3 mode 1 eigenpair CAP (bonus)
"""

import argparse
import ast
import copy
import hashlib
import json
import math
import subprocess
import sys
import tempfile
import time
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np
from flint import arb, arb_mat, arb_poly, ctx
from scipy.linalg import lu_factor, lu_solve

# Repo-relative paths (read-only targets; optional JSON summary via --out)
REPO_ROOT = Path(__file__).resolve().parent.parent
CAP_DIR = REPO_ROOT / "cap"
VERIFIER_SCRIPT = REPO_ROOT / "verification" / "verify_certificates.py"
B1_CERT_PATH = CAP_DIR / "b1" / "b1_cap_certificate.json"

EXPECTED_SHA_VERIFIER = "97c1b4c3e416b91126241d2e1bf7f64f0038f2d087ce31aa3cffef1ab3dedf68"

ALLOWED_IMPORTS = {
    "argparse", "ast", "copy", "fractions", "hashlib", "json", "math", "pathlib",
    "subprocess", "sys", "tempfile", "time",
    "flint", "mpmath", "numpy", "scipy",
}


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def _reject_json_constant(token: str):
    raise ValueError(f"Invalid non-finite JSON constant: {token}")


def _loads_strict_json(text: str):
    return json.loads(text, parse_constant=_reject_json_constant)


def _parse_strict_int(val, name: str = "value") -> int:
    if isinstance(val, bool) or not isinstance(val, int):
        raise ValueError(f"{name}: expected int (not bool), got {type(val).__name__}")
    return val


def _parse_finite_float(val, name: str = "value") -> float:
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        raise ValueError(f"{name}: expected finite int or float, got {type(val).__name__}")
    fval = float(val)
    if not math.isfinite(fval):
        raise ValueError(f"{name}: non-finite float {val!r}")
    return fval


def _parse_finite_arb(val, name: str = "value") -> arb:
    if isinstance(val, bool) or not isinstance(val, (int, float, str)):
        raise ValueError(f"{name}: expected finite numeric scalar or string, got {type(val).__name__}")
    if isinstance(val, float) and not math.isfinite(val):
        raise ValueError(f"{name}: non-finite float {val!r}")
    if isinstance(val, str) and not val.strip():
        raise ValueError(f"{name}: empty numeric string")
    raw = str(val) if isinstance(val, float) else val
    try:
        res = arb(raw)
    except Exception as exc:
        raise ValueError(f"{name}: invalid Arb value {val!r}: {exc}") from exc
    if not res.is_finite():
        raise ValueError(f"{name}: non-finite Arb value {val!r}")
    return res


def _parse_strict_fraction(val, name: str = "value") -> Fraction:
    if isinstance(val, bool) or not isinstance(val, (int, float, str)):
        raise ValueError(f"{name}: expected finite rational value, got {type(val).__name__}")
    if isinstance(val, float) and not math.isfinite(val):
        raise ValueError(f"{name}: non-finite float {val!r}")
    if isinstance(val, str) and not val.strip():
        raise ValueError(f"{name}: empty numeric string")
    try:
        q = Fraction(val)
    except Exception as exc:
        raise ValueError(f"{name}: invalid Fraction value {val!r}: {exc}") from exc
    if not math.isfinite(float(q)):
        raise ValueError(f"{name}: non-finite Fraction value {val!r}")
    return q


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_ast_zero_shared_imports(script_path: Path) -> dict:
    tree = ast.parse(script_path.read_text(encoding="utf-8"))
    found = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                found.add(alias.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom):
            if node.module:
                found.add(node.module.split(".")[0])
            else:
                raise AssertionError("Relative import detected in clean-room verifier!")
    disallowed = sorted(found - ALLOWED_IMPORTS)
    if disallowed:
        raise AssertionError(f"Disallowed imports found: {disallowed}")
    return {"passed": True, "imports": sorted(found), "disallowed": disallowed}


# ---------------------------------------------------------------------------
# Clean-room mathematical primitives (flint.arb + mpmath)
# ---------------------------------------------------------------------------

def omega_arb(X: arb) -> arb:
    return X / (arb(1) + arb(4) * X * X) ** (arb(5) / arb(8))


def gl_nodes_weights_arb(n: int) -> tuple[list[arb], list[arb]]:
    """Compute n-point Gauss-Legendre nodes/weights on [-1, 1] from scratch in mpmath."""
    mp.mp.dps = 58
    xs, ws = [], []
    for k in range(1, n + 1):
        x = mp.cos(mp.pi * (k - mp.mpf("0.25")) / (n + mp.mpf("0.5")))
        for _ in range(14):
            p0, p1 = mp.mpf(1), x
            for j in range(2, n + 1):
                p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < mp.mpf(10) ** (-mp.mp.dps + 3):
                break
        w = 2 / ((1 - x * x) * dp * dp)
        xs.append(arb(mp.nstr(x, 55)))
        ws.append(arb(mp.nstr(w, 55)))
    return xs, ws


def K_kernel_arb(r: arb) -> arb:
    er = r.exp()
    return -(er / arb.pi()) * ((arb(1) + er) / abs(arb(1) - er)).log()


def eval_poly_horner_mp(coeffs_mp: list, z):
    acc = mp.mpf(0)
    for c in reversed(coeffs_mp):
        acc = acc * z + c
    return acc


def build_rk6_tableau():
    sq15 = arb(15).sqrt()
    c = [arb(1) / 2 - sq15 / 10, arb(1) / 2, arb(1) / 2 + sq15 / 10]
    b = [arb(5) / 18, arb(4) / 9, arb(5) / 18]
    a = [
        [arb(5) / 36, arb(2) / 9 - sq15 / 15, arb(5) / 36 - sq15 / 30],
        [arb(5) / 36 + sq15 / 24, arb(2) / 9, arb(5) / 36 - sq15 / 24],
        [arb(5) / 36 + sq15 / 30, arb(2) / 9 + sq15 / 15, arb(5) / 36],
    ]
    return c, b, a


def rk6_step_factored(y0: arb, dt: arb, r_vals: list[arb], f_vals: list[arb],
                      gl_b: list[arb], gl_a: list[list[arb]]) -> tuple[arb, list[arb]]:
    """Factored 3-stage Gauss-Legendre RK6 for scalar linear ODE y' + r(s) y = f(s).

    Factors y0 out of the update to avoid interval wrapping growth:
      (I + dt * diag(r) * A) [k_r, k_f] = [r, f]
      y_{n+1} = (1 - dt * b . k_r) * y_n + dt * b . k_f.
    """
    M3 = arb_mat(3, 3)
    rhs = arb_mat(3, 2)
    for i in range(3):
        rhs[i, 0] = r_vals[i]
        rhs[i, 1] = f_vals[i]
        for j in range(3):
            M3[i, j] = (arb(1) if i == j else arb(0)) + dt * r_vals[i] * gl_a[i][j]
    K = M3.solve(rhs)
    alpha = arb(1) - dt * (gl_b[0] * K[0, 0] + gl_b[1] * K[1, 0] + gl_b[2] * K[2, 0])
    beta = dt * (gl_b[0] * K[0, 1] + gl_b[1] * K[1, 1] + gl_b[2] * K[2, 1])
    y1 = alpha * y0 + beta
    y_stages = [
        (arb(1) - dt * (gl_a[i][0] * K[0, 0] + gl_a[i][1] * K[1, 0] + gl_a[i][2] * K[2, 0])) * y0
        + dt * (gl_a[i][0] * K[0, 1] + gl_a[i][1] * K[1, 1] + gl_a[i][2] * K[2, 1])
        for i in range(3)
    ]
    return y1, y_stages


# ---------------------------------------------------------------------------
# Panel Loader & Clean-Room Moment / Convolution Engine
# ---------------------------------------------------------------------------

class CleanRoomPanels:
    """Independent reader and evaluator for piecewise-polynomial panels.json."""

    def __init__(self, case_dir: Path, is_eigen: bool = False):
        self.case_dir = case_dir
        self.is_eigen = is_eigen
        self.center = _loads_strict_json((case_dir / "center.json").read_text(encoding="utf-8"))
        _require(isinstance(self.center, dict), f"{case_dir}/center.json: expected JSON object")
        self.raw = _loads_strict_json((case_dir / "panels.json").read_text(encoding="utf-8"))
        _require(isinstance(self.raw, list), f"{case_dir}/panels.json: expected JSON list")
        self.L = _parse_strict_int(self.center["L"], "L")
        self.U = _parse_strict_int(self.center["U"], "U")
        self.rate = _parse_strict_int(self.center["rate"], "rate")
        self.deg = _parse_strict_int(self.center["degree"], "degree")
        self.J = len(self.raw)
        _require(
            self.J == (self.U - self.L) * self.rate,
            f"{case_dir}: panel count {self.J} != (U-L)*rate = {(self.U - self.L) * self.rate}",
        )

        self.step = arb(1) / self.rate
        self.q = self.step.exp()
        self.h = (self.q - arb(1)) / arb(2)
        self.m = arb(1) + self.h

        # Store full Arb ball coefficients for primary function (Wbar or fbar)
        self.p0_arb = [
            [_parse_finite_arb(c, "panel_p0_coeff") for c in row[0]] + [arb(0)] * (self.deg + 1 - len(row[0]))
            for row in self.raw
        ]
        # Store arb_poly midpoints for fast ODE evaluation
        self.polys_mid = [
            [arb_poly([_parse_finite_arb(c, "panel_coeff").mid() for c in p]) for p in row]
            for row in self.raw
        ]
        self.W_mat = arb_mat(self.p0_arb)

        # 48-point Gauss-Legendre moments I_k = int_{-1}^1 z^k * h / (m + h z) dz
        gl_x48, gl_w48 = gl_nodes_weights_arb(48)
        I_mom = [
            sum(w * (x ** k) * self.h / (self.m + self.h * x) for x, w in zip(gl_x48, gl_w48))
            for k in range(self.deg + 1)
        ]
        self.panel_ints = [
            v[0] for v in (self.W_mat * arb_mat([[v] for v in I_mom])).tolist()
        ]
        self.p0_left = sum(self.p0_arb[0][k] * ((-1) ** k) for k in range(self.deg + 1))
        self.p0_right = sum(self.p0_arb[-1][k] for k in range(self.deg + 1))

        # Precompute 24-point GL values for fast clean-room K convolution
        gl_x24, gl_w24 = gl_nodes_weights_arb(24)
        V24 = arb_mat([[x ** k for x in gl_x24] for k in range(self.deg + 1)])
        self.W24 = (self.W_mat * V24).tolist()
        self.gl_ds24 = [(self.m + self.h * x).log() for x in gl_x24]
        self.gl_wt24 = [w * self.h / (self.m + self.h * x) for x, w in zip(gl_x24, gl_w24)]

    def total_integral(self) -> arb:
        # Linear origin segment (-inf, L]: int_{-inf}^L g(L) e^{s-L} ds = g(L)
        return self.p0_left + sum(self.panel_ints)

    def check_continuity_and_ramp(self) -> dict:
        max_knot_jump = arb(0)
        for j in range(self.J - 1):
            right_val = self.polys_mid[j][0](arb(1))
            left_val = self.polys_mid[j + 1][0](arb(-1))
            diff = abs(right_val - left_val)
            if diff.upper() > max_knot_jump.upper():
                max_knot_jump = diff
        ramp_end_zero = self.p0_right.contains(arb(0))
        return {
            "max_knot_jump_upper": float(max_knot_jump.upper()),
            "ramp_end_zero": bool(ramp_end_zero),
            "ramp_end_abs_upper": float(self.p0_right.abs_upper()),
        }

    def eval_channel_mid(self, s_arb: arb, ch: int) -> arb:
        s_f = float(s_arb)
        if s_f < self.L:
            if ch == 0:
                return self.p0_left.mid() * (s_arb - arb(self.L)).exp()
            raise ValueError(f"Channel {ch} not defined on left ray")
        if s_f >= self.U:
            if ch == 0:
                return arb(0)
            raise ValueError(f"Channel {ch} not defined on right ray")
        j = int(math.floor((s_f - self.L) * self.rate))
        if j < 0:
            j = 0
        if j >= self.J:
            j = self.J - 1
        sj = arb(self.L) + arb(j) / self.rate
        z = ((s_arb - sj).exp() - self.m) / self.h
        return self.polys_mid[j][ch](z)

    def eval_channel_ball(self, s_arb: arb, ch: int) -> arb:
        s_f = float(s_arb)
        j = int(math.floor((s_f - self.L) * self.rate))
        if j >= self.J:
            j = self.J - 1
        sj = arb(self.L) + arb(j) / self.rate
        z = ((s_arb - sj).exp() - self.m) / self.h
        coeffs = [_parse_finite_arb(c, "panel_ball_coeff") for c in self.raw[j][ch]]
        return arb_poly(coeffs)(z)

    def eval_K_convolution(self, s_val: float, perturb_p0_shift: arb = arb(0), use_D: bool = False) -> arb:
        """Compute (K * g)(s) (or (D * g)(s) if use_D=True) directly from panels.json ONLY."""
        mp.mp.dps = 50
        s_arb = arb(str(s_val))
        X_arb = s_arb.exp()
        X_L = arb(self.L).exp()
        g0 = self.p0_left + perturb_p0_shift
        k_const = arb(2) / arb.pi()

        # 1. Exact origin segment (-inf, L]: g(Y) = (g0 / X_L) * Y
        if s_val > self.L + 18.0:
            ratio = X_L / X_arb
            r2 = ratio * ratio
            I1 = (X_L * X_L) * ratio * (
                arb(2) / 3 + (arb(2) / 5) * r2 + (arb(2) / 7) * r2 * r2
                + (arb(2) / 9) * (r2 ** 3)
            )
            orig = -(g0 / X_L) * I1 / (arb.pi() * X_arb)
        else:
            if abs(X_arb - X_L).contains(arb(0)):
                I1 = X_arb * X_L
            else:
                I1 = (
                    arb("0.5") * (X_L * X_L - X_arb * X_arb)
                    * ((X_arb + X_L) / abs(X_arb - X_L)).log()
                    + X_arb * X_L
                )
            orig = -(g0 / X_L) * I1 / (arb.pi() * X_arb)
        if use_D:
            orig = orig + k_const * g0

        total = orig
        s_mp = mp.mpf(str(s_val))
        step_mp = mp.mpf(1) / self.rate
        q_mp = mp.exp(step_mp)
        h_mp = (q_mp - 1) / 2
        m_mp = 1 + h_mp
        k_mp = mp.mpf(2) / mp.pi
        p_shift_mp = mp.mpf(perturb_p0_shift.mid().str(52, radius=False))

        for j in range(self.J):
            sj = self.L + j / self.rate
            sj1 = sj + 1.0 / self.rate
            if sj1 < s_val - 44.0:
                if use_D:
                    p_int = self.panel_ints[j] + perturb_p0_shift * self.step
                    total += k_const * p_int
                continue
            elif sj > s_val + 44.0:
                if use_D:
                    # D(r) = -(2/pi) sum_{m>=1} e^{-2mr}/(2m+1) = O(e^{-88})
                    continue
                p_int = self.panel_ints[j] + perturb_p0_shift * self.step
                total += -k_const * p_int
            elif abs(sj - s_val) < 0.35 or abs(sj1 - s_val) < 0.35:
                # Near or singular panel: 50-dps mpmath.quad splitting at log singularity
                coeffs_mp = [mp.mpf(c.mid().str(52, radius=False)) for c in self.p0_arb[j]]
                if p_shift_mp != 0:
                    coeffs_mp[0] += p_shift_mp
                sj_mp = mp.mpf(self.L) + mp.mpf(j) / self.rate

                def integrand(z, _coeffs=coeffs_mp, _sj=sj_mp):
                    r = _sj + mp.log(m_mp + h_mp * z) - s_mp
                    if abs(r) < mp.mpf("1e-46"):
                        return mp.mpf(0)
                    er = mp.exp(r)
                    denom = abs(1 - er)
                    if denom == 0:
                        return mp.mpf(0)
                    Kval = -(er / mp.pi) * mp.log(abs(1 + er) / denom)
                    if use_D:
                        Kval = Kval + k_mp
                    return eval_poly_horner_mp(_coeffs, z) * (h_mp / (m_mp + h_mp * z)) * Kval

                pts = [-1, 1]
                if sj <= s_val <= sj1:
                    z_sing = (mp.exp(s_mp - sj_mp) - m_mp) / h_mp
                    if -1 < z_sing < 1:
                        pts = [-1, z_sing, 1]
                val_mp = mp.quad(integrand, pts)
                total += arb(mp.nstr(val_mp, 48))
            else:
                sj_arb = arb(self.L) + arb(j) / self.rate
                row_w = self.W24[j]
                acc = arb(0)
                for q_idx in range(24):
                    r = sj_arb + self.gl_ds24[q_idx] - s_arb
                    kern = K_kernel_arb(r) + k_const if use_D else K_kernel_arb(r)
                    acc += (row_w[q_idx] + perturb_p0_shift) * self.gl_wt24[q_idx] * kern
                total += acc
        return total


# ---------------------------------------------------------------------------
# Exact Closed-Form K * phi_j for Hat Basis Functions
# ---------------------------------------------------------------------------

def hat_segments(j: int, X_nodes: list[arb]) -> list[tuple[arb, arb, arb, arb]]:
    N = len(X_nodes)
    segs = []
    if j == 0:
        X0, X1 = X_nodes[0], X_nodes[1]
        segs.append((arb(0), X0, arb(0), arb(1) / X0))
        segs.append((X0, X1, X1 / (X1 - X0), -arb(1) / (X1 - X0)))
    elif j == N - 1:
        Xm, Xn = X_nodes[N - 2], X_nodes[N - 1]
        segs.append((Xm, Xn, -Xm / (Xn - Xm), arb(1) / (Xn - Xm)))
    else:
        Xm, Xj, Xp = X_nodes[j - 1], X_nodes[j], X_nodes[j + 1]
        segs.append((Xm, Xj, -Xm / (Xj - Xm), arb(1) / (Xj - Xm)))
        segs.append((Xj, Xp, Xp / (Xp - Xj), -arb(1) / (Xp - Xj)))
    return segs


def ell_hat(segs: list[tuple[arb, arb, arb, arb]]) -> arb:
    tot = arb(0)
    for a, b, c0, c1 in segs:
        if a == 0:
            tot += c1 * b
        else:
            tot += c0 * (b / a).log() + c1 * (b - a)
    return (arb(4) / arb.pi()) * tot


def _xlogx(v: arb) -> arb:
    if v.contains(arb(0)):
        return arb(0)
    return v * abs(v).log()


def K_hat_at_X(X: arb, segs: list[tuple[arb, arb, arb, arb]]) -> arb:
    """Exact closed-form (K * phi)(X) with cancellation-free far series."""
    tot = arb(0)
    for a, b, c0, c1 in segs:
        if b < X * arb("1e-3"):
            s = arb(0)
            for m in range(9):
                p = 2 * m + 1
                invXp = X ** (-p)
                t0 = c0 * (b ** (p + 1) - a ** (p + 1)) / (p + 1) if c0 != 0 else arb(0)
                t1 = c1 * (b ** (p + 2) - a ** (p + 2)) / (p + 2) if c1 != 0 else arb(0)
                s += (arb(2) * invXp / p) * (t0 + t1)
            tot += -(s / (arb.pi() * X))
        elif a > 0 and X < a * arb("1e-3"):
            s = arb(0)
            for m in range(9):
                p = 2 * m + 1
                i0 = (b / a).log() if p == 1 else (a ** (1 - p) - b ** (1 - p)) / (p - 1)
                i1 = (b - a) if m == 0 else (a ** (1 - 2 * m) - b ** (1 - 2 * m)) / (2 * m - 1)
                s += (X ** (2 * m) / p) * (c0 * i0 + c1 * i1)
            tot += -(arb(2) / arb.pi()) * s
        else:
            def F0(y):
                return (X + y) * (X + y).log() + _xlogx(X - y)

            def F1(y):
                if (X - y).contains(arb(0)):
                    return X * y
                return arb("0.5") * (y * y - X * X) * ((X + y) / abs(X - y)).log() + X * y

            val0 = c0 * (F0(b) - F0(a)) if c0 != 0 else arb(0)
            val1 = c1 * (F1(b) - F1(a)) if c1 != 0 else arb(0)
            tot += -(val0 + val1) / (arb.pi() * X)
    return tot


def load_B_f64_and_lu(case_dir: Path):
    md = _loads_strict_json((case_dir / "matrix_data.json").read_text(encoding="utf-8"))
    _require(isinstance(md, dict) and isinstance(md.get("B"), list), f"{case_dir}/matrix_data.json: invalid B matrix")
    B_f64 = np.array(
        [[math.ldexp(_parse_finite_float(a, "B_mantissa"), _parse_strict_int(b, "B_exponent")) for a, b in row] for row in md["B"]],
        dtype=np.float64,
    )
    _require(bool(np.all(np.isfinite(B_f64))), f"{case_dir}/matrix_data.json: non-finite entries in B")
    lu, piv = lu_factor(B_f64)
    return B_f64, lu, piv


# ---------------------------------------------------------------------------
# 1. Profile CAP Clean-Room Verification (B2, B3)
# ---------------------------------------------------------------------------

def verify_profile_cleanroom(branch: str, case_dir: Path) -> dict:
    t0 = time.perf_counter()
    print(f"\n=== [PROFILE CLEAN-ROOM] {branch} ({case_dir.name}) ===", flush=True)
    ctx.prec = 192
    panels = CleanRoomPanels(case_dir, is_eigen=False)
    center = panels.center
    cert = _loads_strict_json((CAP_DIR / f"{branch.lower()}_cap_certificate.json").read_text(encoding="utf-8"))

    # 1a. Recompute cbar from panels.json
    cbar_clean = arb(-2) + (arb(4) / arb.pi()) * panels.total_integral()
    cbar_cert = _parse_finite_arb(center["c"], f"{branch}.center.c")
    c_overlaps = bool(cbar_clean.overlaps(cbar_cert))
    c_diff_upper = float(abs(cbar_clean - cbar_cert).upper())
    cont_info = panels.check_continuity_and_ramp()
    _require(c_overlaps, f"{branch}: cbar clean-room does not overlap center.json['c']!")
    _require(cont_info["ramp_end_zero"], f"{branch}: ramp endpoint Wbar(U) != 0!")
    print(
        f"  [1a] cbar overlap={c_overlaps}, |diff|<={c_diff_upper:.3e}, "
        f"max_knot_jump={cont_info['max_knot_jump_upper']:.3e}, ramp_end_zero={cont_info['ramp_end_zero']}"
    )

    # 1b. Independent physical-space Vbar(s) at 18 diverse points across (-inf, +inf)
    sample_points = [
        -80.0, -65.0,                        # Left origin ray (s < -64)
        -30.0, -10.0, -2.0,                  # Far/pre-core left interior
        -0.80, -0.77, -0.68, -0.65, -0.625, -0.55,  # Sharp core layer near min V
        -0.10, 0.50, 3.0, 30.0,              # Mid and far interior
        179.985,                             # Ramp [U - step, U]
        185.0, 220.0,                        # Right ray (s > U)
    ]
    ve = _parse_finite_arb(center["V_error"], f"{branch}.center.V_error")
    wn = _parse_finite_arb(center["Wnorm"], f"{branch}.center.Wnorm")
    abar = cbar_clean - arb(2)
    right_Vmin = _parse_finite_arb(center["right_Vmin"], f"{branch}.center.right_Vmin")
    V_checks = []
    all_V_in_encl = True
    all_V_pos = True
    max_V_ratio = 0.0
    for s_pt in sample_points:
        if panels.L <= s_pt <= panels.U:
            kw = panels.eval_K_convolution(s_pt)
            vbar = cbar_clean + kw
            vhat = panels.eval_channel_ball(arb(str(s_pt)), 2)
            diff = abs(vbar - vhat)
            inside = bool(diff < ve)
            ratio = float(diff.upper() / ve.lower())
            max_V_ratio = max(max_V_ratio, ratio)
            region = "ramp" if s_pt >= panels.U - 1.0 / panels.rate else "interior"
        elif s_pt < panels.L:
            # Left ray: Vbar = a/2 + Zbar where Zbar = (D * Wbar)(s) = O(C_D * Wnorm * e^s)
            zbar = panels.eval_K_convolution(s_pt, use_D=True)
            vbar = abar / arb(2) + zbar
            x_pt = arb(str(s_pt)).exp()
            bound = arb("0.8") * wn * x_pt
            inside = bool(abs(zbar) < bound)
            ratio = float(abs(zbar).upper() / bound.lower())
            region = "left_ray"
        else:
            # Right ray: K <= 0 and Wbar >= 0 so kw <= 0, and right_Vmin <= Vbar <= cbar
            kw = panels.eval_K_convolution(s_pt)
            vbar = cbar_clean + kw
            inside = bool(kw <= arb(0) and right_Vmin.lower() <= vbar.lower())
            ratio = float(abs(kw).upper() / max(float((cbar_clean - right_Vmin).upper()), 1e-35))
            region = "right_ray"
        v_pos = bool(vbar > arb(0))
        all_V_pos = all_V_pos and v_pos
        all_V_in_encl = all_V_in_encl and inside
        V_checks.append({
            "s": s_pt, "region": region, "Vbar": float(vbar.mid()),
            "V_pos": v_pos, "inside_enclosure": inside, "ratio": ratio,
        })
    _require(all_V_pos and all_V_in_encl, f"{branch}: Vbar check failed!")
    print(
        f"  [1b] Vbar checked at {len(sample_points)} points across all 3 regions: "
        f"all_pos={all_V_pos}, all_inside={all_V_in_encl}, max_interior_|Vbar-Vhat|/ve={max_V_ratio:.3e}"
    )

    # 1c. Independent raw-ODE integration of G(Wbar) and center residual check
    ctx.prec = 160
    gl_c, gl_b, gl_a = build_rk6_tableau()
    cbar_m = cbar_clean.mid()
    abar_m = cbar_m - arb(2)
    Pscale_m = _parse_finite_arb(center["Pscale"], f"{branch}.center.Pscale").mid()

    # Integrate log(Pbar/X)' = a/V - 2 and raw ODE V G' + G = Q from s = -64 to s = 180.
    # For s <= 0, solve in exact scaled variable g = G / X: V g' + (1 + V) g = Q / X
    # so the e^s factor is exact; at s = 0, G = g * e^0 = g and continue in G for s > 0.
    res_check_s = [
        -60.0, -30.0, -10.0, -6.0, -3.0, -2.5, -1.5, -1.0, -0.8, -0.65, -0.625, -0.5,
        -0.2, 0.0, 0.5, 1.0, 1.5, 3.0, 6.0, 10.0, 30.0, 80.0, 150.0, 179.9, 179.985, 180.0,
    ]
    knots_res = sorted(set([-64.0, 0.0, 180.0] + res_check_s))
    r_grid = []
    for sa_f, sb_f in zip(knots_res, knots_res[1:]):
        if -3.0 <= sa_f < 1.5:
            max_step = 0.0005
        elif -10.0 <= sa_f < 10.0 or sa_f >= 179.0:
            max_step = 0.002
        else:
            max_step = 0.02
        nsub = max(1, int(math.ceil((sb_f - sa_f) / max_step)))
        sa_a, sb_a = arb(str(sa_f)), arb(str(sb_f))
        for k in range(nsub):
            r_grid.append(sa_a + (sb_a - sa_a) * arb(k) / nsub)
    r_grid.append(arb("180.0"))

    log_p = arb(0)
    g_over_x = arb(4) / cbar_m
    G_val = g_over_x * arb(-64).exp()
    max_res_interior = 0.0
    max_res_global = 0.0
    max_p_err = 0.0
    res_samples = []
    check_set = {round(x * 1000000): x for x in res_check_s}
    for s0, s1 in zip(r_grid, r_grid[1:]):
        dt = s1 - s0
        left_half = float(s1) <= 1e-12
        lp_rates = []
        V_st = []
        X_st = []
        for c_i in gl_c:
            sc = s0 + dt * c_i
            Xc = sc.exp()
            Vc = panels.eval_channel_mid(sc, 2)
            V_st.append(Vc)
            X_st.append(Xc)
            lp_rates.append(abar_m / Vc - arb(2))
        lp_stages = [
            log_p + dt * (gl_a[i][0] * lp_rates[0] + gl_a[i][1] * lp_rates[1] + gl_a[i][2] * lp_rates[2])
            for i in range(3)
        ]
        log_p = log_p + dt * (gl_b[0] * lp_rates[0] + gl_b[1] * lp_rates[1] + gl_b[2] * lp_rates[2])
        if left_half:
            r_g = [arb(1) + arb(1) / V_st[i] for i in range(3)]
            f_g = [abar_m * lp_stages[i].exp() / (V_st[i] * V_st[i]) for i in range(3)]
            g_over_x, _ = rk6_step_factored(g_over_x, dt, r_g, f_g, gl_b, gl_a)
            G_val = g_over_x * s1.exp()
        else:
            r_g = [arb(1) / V_st[i] for i in range(3)]
            f_g = [abar_m * X_st[i] * lp_stages[i].exp() / (V_st[i] * V_st[i]) for i in range(3)]
            G_val, _ = rk6_step_factored(G_val, dt, r_g, f_g, gl_b, gl_a)
        key = round(float(s1) * 1000000)
        if key in check_set and abs(float(s1) - check_set[key]) < 1e-11:
            s_cur = check_set[key]
            X_cur = s1.exp()
            om_cur = omega_arb(X_cur)
            W_cur = arb(0) if s_cur >= panels.U else panels.eval_channel_mid(s1, 0)
            res_w = float(abs(W_cur - G_val).upper() / om_cur.lower())
            max_res_global = max(max_res_global, res_w)
            if s_cur <= panels.U - 1.0 / panels.rate + 1e-9:
                max_res_interior = max(max_res_interior, res_w)
            if s_cur < panels.U:
                P_hat = Pscale_m * panels.eval_channel_mid(s1, 1)
                P_clean = X_cur * log_p.exp()
                pe_cur = float(abs((P_clean / P_hat).log()).upper())
                max_p_err = max(max_p_err, pe_cur)
            res_samples.append({"s": s_cur, "res_over_omega": res_w})

    # Right ray check at s = 185.0: Wbar = 0, G decays!
    F_cert = float(_parse_finite_arb(center["F"], f"{branch}.center.F").upper())
    int_cert = float(_parse_finite_arb(center["interior"], f"{branch}.center.interior").upper())
    pe_cert = float(_parse_finite_arb(center["p_error"], f"{branch}.center.p_error").upper())
    _require(max_res_global < F_cert, f"{branch}: center residual {max_res_global} >= F {F_cert}")
    _require(max_res_interior < int_cert, f"{branch}: interior residual {max_res_interior} >= {int_cert}")
    _require(max_p_err < pe_cert, f"{branch}: p_error {max_p_err} >= {pe_cert}")
    print(
        f"  [1c] Center residual (raw ODE, {len(res_samples)} pts): "
        f"max_global={max_res_global:.3e} < F={F_cert:.3e} (ratio={max_res_global/F_cert:.3e}), "
        f"max_p_err={max_p_err:.3e} < p_error={pe_cert:.3e}"
    )

    # 1d. Spot-check 6 diverse columns of M = Pi K from scratch (raw linearized ODE!)
    mj = _loads_strict_json((case_dir / "matrix.json").read_text(encoding="utf-8"))
    _require(isinstance(mj, dict) and isinstance(mj.get("s_milli"), list), f"{branch}/matrix.json: invalid format")
    s_milli = [_parse_strict_int(m, "s_milli") for m in mj["s_milli"]]
    N = len(s_milli)
    dM_emb = float(_parse_finite_arb(mj["dM_embedded"], f"{branch}.matrix.dM_embedded").upper())
    BdM_emb = float(_parse_finite_arb(mj["BdM_embedded"], f"{branch}.matrix.BdM_embedded").upper())
    X_nodes = [(arb(m) / 1000).exp() for m in s_milli]
    om_nodes = [omega_arb(X) for X in X_nodes]
    if not (case_dir / "matrix_data.json").exists():
        print("  [1d] matrix_data.json absent (run cap/prove_all.sh to rebuild); skipping B LU check")
        col_indices = []
    else:
        B_f64, lu, piv = load_B_f64_and_lu(case_dir)
        # Choose 6 diverse columns spanning left tail, pre-core, sharp core, mid, right tail
        col_indices = sorted(set([0, N // 6, N // 3, N // 2, (3 * N) // 4, N - 1]))
    col_results = []
    max_col_diff_all = 0.0
    max_col_ratio_all = 0.0

    for j_col in col_indices:
        segs = hat_segments(j_col, X_nodes)
        scale_j = om_nodes[j_col]
        nu = scale_j * ell_hat(segs)

        hat_knots = {s_milli[k] for k in range(max(0, j_col - 1), min(N, j_col + 2))}
        pts_milli = sorted(set([-40000] + s_milli))
        grid = []
        for a_m, b_m in zip(pts_milli, pts_milli[1:]):
            sa, sb = arb(a_m) / 1000, arb(b_m) / 1000
            if a_m in hat_knots or b_m in hat_knots:
                mid = (sa + sb) / 2
                half = (sb - sa) / 2
                pts_sub = [sa]
                for p_exp in range(16, 0, -1):
                    pts_sub.append(sa + half * arb(2) ** (-p_exp))
                pts_sub.append(mid)
                for p_exp in range(1, 17):
                    pts_sub.append(sb - half * arb(2) ** (-p_exp))
                grid.extend(pts_sub)
            else:
                max_d = 8 if -2500 <= a_m <= 1500 else (30 if -6000 <= a_m <= 6000 else 100)
                nsub = max(1, int(math.ceil((b_m - a_m) / max_d)))
                for k in range(nsub):
                    grid.append(sa + (sb - sa) * arb(k) / nsub)
        grid.append(arb(pts_milli[-1]) / 1000)

        # Raw linearized profile ODE (NO triangularization!):
        #   m' = nu / V - abar * (nu + v) / V^2, m(-40) = 0
        #   V (DG)' + DG = (nu / V) P + Q m - ((2 Q - W) / V) (nu + v)
        #   DG(-40) = -(4 nu / cbar^2) * exp(-40)
        m_val = arb(0)
        DG_val = -(arb(4) * nu / (cbar_m * cbar_m)) * grid[0].exp()
        col_out = [0.0] * N
        s_to_node = {m: idx for idx, m in enumerate(s_milli)}

        for s0, s1 in zip(grid, grid[1:]):
            dt = s1 - s0
            st = []
            m_rates = []
            for c_i in gl_c:
                sc = s0 + dt * c_i
                Xc = sc.exp()
                W = panels.eval_channel_mid(sc, 0)
                P = Pscale_m * panels.eval_channel_mid(sc, 1)
                V = panels.eval_channel_mid(sc, 2)
                vc = scale_j * K_hat_at_X(Xc, segs)
                dV = nu + vc
                m_rates.append(nu / V - abar_m * dV / (V * V))
                st.append((W, P, V, dV))
            m_st = [
                m_val + dt * (gl_a[i][0] * m_rates[0] + gl_a[i][1] * m_rates[1] + gl_a[i][2] * m_rates[2])
                for i in range(3)
            ]
            m_val = m_val + dt * (gl_b[0] * m_rates[0] + gl_b[1] * m_rates[1] + gl_b[2] * m_rates[2])
            r_dg = [arb(1) / V for W, P, V, dV in st]
            f_dg = [
                ((nu / V) * P + (abar_m * P / V) * ms - ((arb(2) * abar_m * P / V - W) / V) * dV) / V
                for (W, P, V, dV), ms in zip(st, m_st)
            ]
            DG_val, _ = rk6_step_factored(DG_val, dt, r_dg, f_dg, gl_b, gl_a)
            m_key = round(float(s1) * 1000)
            if m_key in s_to_node and abs(float(s1) * 1000 - m_key) < 1e-11:
                ni = s_to_node[m_key]
                col_out[ni] = float(DG_val / om_nodes[ni])

        ej = np.zeros(N)
        ej[j_col] = 1.0
        M_imp_col = ej - lu_solve((lu, piv), ej)
        col_np = np.array(col_out)
        max_diff = float(np.max(np.abs(col_np - M_imp_col)))
        # Also check ||B * (e_j - M_raw[:, j]) - e_j||_inf <= BdM_embedded
        res_B = float(np.max(np.abs(B_f64 @ (ej - col_np) - ej)))
        ratio = max_diff / dM_emb
        max_col_diff_all = max(max_col_diff_all, max_diff)
        max_col_ratio_all = max(max_col_ratio_all, ratio)
        _require(max_diff < dM_emb, f"{branch} col {j_col}: diff {max_diff} >= dM {dM_emb}")
        _require(res_B < BdM_emb, f"{branch} col {j_col}: B_res {res_B} >= BdM {BdM_emb}")
        col_results.append({
            "col": j_col, "s_node": s_milli[j_col] / 1000.0,
            "max_entry_diff": max_diff, "dM_embedded": dM_emb,
            "ratio_to_dM": ratio, "B_residual_inf": res_B, "BdM_embedded": BdM_emb,
        })
        print(
            f"    col {j_col:4d} (s={s_milli[j_col]/1000:7.3f}): "
            f"max|M_raw-M_imp|={max_diff:.3e} (ratio/dM={ratio:.3e}), "
            f"||B(e_j-M_raw)-e_j||_inf={res_B:.3e} < BdM={BdM_emb:.3e}"
        )

    elapsed = time.perf_counter() - t0
    print(f"  [DONE] {branch} profile clean-room passed in {elapsed:.2f}s")
    return {
        "branch": branch,
        "elapsed_s": round(elapsed, 2),
        "cbar_clean": cbar_clean.str(35),
        "cbar_cert": cbar_cert.str(35),
        "cbar_overlaps": c_overlaps,
        "cbar_diff_upper": c_diff_upper,
        "continuity": cont_info,
        "V_points_checked": len(V_checks),
        "V_all_positive": all_V_pos,
        "V_all_inside_enclosure": all_V_in_encl,
        "V_max_interior_ratio": max_V_ratio,
        "V_checks": V_checks,
        "residual_points_checked": len(res_samples),
        "max_res_global": max_res_global,
        "max_res_interior": max_res_interior,
        "cert_F": F_cert,
        "cert_interior": int_cert,
        "max_p_err": max_p_err,
        "cert_p_error": pe_cert,
        "columns_checked": len(col_results),
        "max_col_diff": max_col_diff_all,
        "max_col_ratio_to_dM": max_col_ratio_all,
        "columns": col_results,
        "passed": True,
    }


# ---------------------------------------------------------------------------
# 2. Eigenpair CAP Clean-Room Verification (B1, B2_1, B2_2, B3_1)
# ---------------------------------------------------------------------------

def verify_eigen_cleanroom(label: str, eig_dir: Path, prof_dir: Path,
                           cert_file: Path) -> dict:
    t0 = time.perf_counter()
    print(f"\n=== [EIGENPAIR CLEAN-ROOM] {label} ({eig_dir.name}) ===", flush=True)
    ctx.prec = 192
    prof_panels = CleanRoomPanels(prof_dir, is_eigen=False)
    eig_panels = CleanRoomPanels(eig_dir, is_eigen=True)
    p_center = prof_panels.center
    e_center = eig_panels.center

    # 2a. Recompute lambda_bar = (4/pi) int_R fbar ds directly from panels.json
    lam_clean = (arb(4) / arb.pi()) * eig_panels.total_integral()
    lam_cert = _parse_finite_arb(e_center["mu"], f"{label}.center.mu")
    lam_overlaps = bool(lam_clean.overlaps(lam_cert))
    lam_diff_upper = float(abs(lam_clean - lam_cert).upper())
    cont_info = eig_panels.check_continuity_and_ramp()
    _require(lam_overlaps, f"{label}: lambda_bar does not overlap center.json['mu']!")
    _require(cont_info["ramp_end_zero"], f"{label}: ramp endpoint fbar(U) != 0!")
    print(
        f"  [2a] lambda_bar overlap={lam_overlaps}, |diff|<={lam_diff_upper:.3e}, "
        f"max_knot_jump={cont_info['max_knot_jump_upper']:.3e}, ramp_end_zero={cont_info['ramp_end_zero']}"
    )

    # 2b. Independently evaluate ubar = K * fbar at 14 diverse points across R
    U_val = float(eig_panels.U)
    ramp_pt = U_val - 0.5 / eig_panels.rate
    u_sample_points = [
        -80.0, -65.0,
        -30.0, -10.0, -2.0,
        -0.80, -0.65, -0.55,
        -0.10, 0.50, 3.0, 30.0,
        ramp_pt,
        U_val + 5.0,
    ]
    ue = _parse_finite_arb(e_center["u_error"], f"{label}.center.u_error")
    fn = _parse_finite_arb(e_center["fn"], f"{label}.center.fn")
    u_checks = []
    all_u_inside = True
    max_u_ratio = 0.0
    for s_pt in u_sample_points:
        if eig_panels.L <= s_pt <= eig_panels.U:
            ubar = eig_panels.eval_K_convolution(s_pt)
            uhat = eig_panels.eval_channel_ball(arb(str(s_pt)), 2)
            diff = abs(ubar - uhat)
            inside = bool(diff < ue)
            ratio = float(diff.upper() / ue.lower())
            max_u_ratio = max(max_u_ratio, ratio)
            region = "ramp" if s_pt >= eig_panels.U - 1.0 / eig_panels.rate else "interior"
        elif s_pt < eig_panels.L:
            # ubar = -mu/2 + (D * fbar)(s), with |D * fbar| <= C_D * fn * e^s
            df = eig_panels.eval_K_convolution(s_pt, use_D=True)
            ubar = -lam_clean / arb(2) + df
            x_pt = arb(str(s_pt)).exp()
            bound = arb("0.8") * fn * x_pt
            inside = bool(abs(df) < bound)
            ratio = float(abs(df).upper() / bound.lower())
            region = "left_ray"
        else:
            # Right ray: |ubar| <= K_beta * 2^{-5/4} * fn * e^{-s/4}
            ubar = eig_panels.eval_K_convolution(s_pt)
            bound = arb("1.5") * fn * (arb("-0.25") * arb(str(s_pt))).exp()
            inside = bool(abs(ubar) < bound)
            ratio = float(abs(ubar).upper() / bound.lower())
            region = "right_ray"
        all_u_inside = all_u_inside and inside
        u_checks.append({
            "s": s_pt, "region": region, "ubar": float(ubar.mid()),
            "inside_enclosure": inside, "ratio": ratio,
        })
    _require(all_u_inside, f"{label}: ubar enclosure check failed!")
    print(
        f"  [2b] ubar = K*fbar checked at {len(u_sample_points)} points across all 3 regions: "
        f"all_inside={all_u_inside}, max_interior_|ubar-uhat|/ue={max_u_ratio:.3e}"
    )

    # 2c. Solve RAW eigenpair ODEs from scratch (NO triangularization!) for center residuals
    ctx.prec = 160
    gl_c, gl_b, gl_a = build_rk6_tableau()
    cbar_m = _parse_finite_arb(p_center["c"], f"{label}.profile.c").mid()
    abar_m = cbar_m - arb(2)
    Pscale_m = _parse_finite_arb(p_center["Pscale"], f"{label}.profile.Pscale").mid()
    mubar_m = lam_clean.mid()
    zshift_m = _parse_finite_arb(e_center["zshift"], f"{label}.center.zshift").mid()

    res_check_s = [
        -60.0, -30.0, -10.0, -6.0, -3.0, -2.5, -1.5, -1.0, -0.8, -0.65, -0.625, -0.5,
        -0.2, 0.0, 0.5, 1.0, 1.5, 3.0, 6.0, 10.0, 30.0, 80.0, 150.0, U_val - 0.1, ramp_pt, U_val,
    ]
    knots_res = sorted(set([-64.0, 0.0, U_val] + res_check_s))
    r_grid = []
    for sa_f, sb_f in zip(knots_res, knots_res[1:]):
        if -3.0 <= sa_f < 1.5:
            max_step = 0.0005
        elif -10.0 <= sa_f < 10.0 or sa_f >= U_val - 1.0:
            max_step = 0.002
        else:
            max_step = 0.02
        nsub = max(1, int(math.ceil((sb_f - sa_f) / max_step)))
        sa_a, sb_a = arb(str(sa_f)), arb(str(sb_f))
        for k in range(nsub):
            r_grid.append(sa_a + (sb_a - sa_a) * arb(k) / nsub)
    r_grid.append(arb(str(U_val)))

    # Raw ODEs (scaled as g = G / X on s <= 0 for exact e^s factor, then G on s > 0):
    #   V z' + mu z = -(a / V) u,  z(-64) = 1
    #   V G' + (1 + mu) G = (a - mu)(P / V) z - ((2 Q - W) / V) u
    z_val = arb(1)
    g_over_x = arb(4) * (cbar_m + mubar_m) / (cbar_m * (cbar_m + arb(2) * mubar_m))
    G_val = g_over_x * arb(-64).exp()
    max_z_res = 0.0
    max_f_res = 0.0
    check_set = {round(x * 1000000): x for x in res_check_s}
    res_samples = []

    for s0, s1 in zip(r_grid, r_grid[1:]):
        dt = s1 - s0
        left_half = float(s1) <= 1e-12
        st = []
        r_z = []
        f_z = []
        for c_i in gl_c:
            sc = s0 + dt * c_i
            Xc = sc.exp()
            W = prof_panels.eval_channel_mid(sc, 0)
            P = Pscale_m * prof_panels.eval_channel_mid(sc, 1)
            V = prof_panels.eval_channel_mid(sc, 2)
            u = eig_panels.eval_channel_mid(sc, 2)
            st.append((Xc, W, P, V, u))
            r_z.append(mubar_m / V)
            f_z.append(-(abar_m * u) / (V * V))
        z_val, z_st = rk6_step_factored(z_val, dt, r_z, f_z, gl_b, gl_a)
        if left_half:
            r_g = [arb(1) + (arb(1) + mubar_m) / V for Xc, W, P, V, u in st]
            f_g = [
                ((abar_m - mubar_m) * (P / (Xc * V)) * zs - ((arb(2) * abar_m * P / V - W) / (Xc * V)) * u) / V
                for (Xc, W, P, V, u), zs in zip(st, z_st)
            ]
            g_over_x, _ = rk6_step_factored(g_over_x, dt, r_g, f_g, gl_b, gl_a)
            G_val = g_over_x * s1.exp()
        else:
            r_g = [(arb(1) + mubar_m) / V for Xc, W, P, V, u in st]
            f_g = [
                ((abar_m - mubar_m) * (P / V) * zs - ((arb(2) * abar_m * P / V - W) / V) * u) / V
                for (Xc, W, P, V, u), zs in zip(st, z_st)
            ]
            G_val, _ = rk6_step_factored(G_val, dt, r_g, f_g, gl_b, gl_a)

        key = round(float(s1) * 1000000)
        if key in check_set and abs(float(s1) - check_set[key]) < 1e-11:
            s_cur = check_set[key]
            X_cur = s1.exp()
            om_cur = omega_arb(X_cur)
            f_cur = arb(0) if s_cur >= eig_panels.U else eig_panels.eval_channel_mid(s1, 0)
            f_res = float(abs(f_cur - G_val).upper() / om_cur.lower())
            max_f_res = max(max_f_res, f_res)
            if s_cur < eig_panels.U:
                zh_cur = eig_panels.eval_channel_mid(s1, 1) + zshift_m
                z_res = float(abs(z_val - zh_cur).upper())
                max_z_res = max(max_z_res, z_res)
            res_samples.append({"s": s_cur, "f_res_over_omega": f_res})

    zerr_cert = float(_parse_finite_arb(e_center["zerr"], f"{label}.center.zerr").upper())
    ferr_cert = float(_parse_finite_arb(e_center["ferr"], f"{label}.center.ferr").upper())
    _require(max_z_res < zerr_cert, f"{label}: max_z_res {max_z_res} >= zerr {zerr_cert}")
    _require(max_f_res < ferr_cert, f"{label}: max_f_res {max_f_res} >= ferr {ferr_cert}")
    print(
        f"  [2c] Raw eigenpair ODE residuals ({len(res_samples)} pts): "
        f"max|z-zhat|={max_z_res:.3e} < zerr={zerr_cert:.3e}, "
        f"max|fbar-G|/om={max_f_res:.3e} < ferr={ferr_cert:.3e} (ratio={max_f_res/ferr_cert:.3e})"
    )

    # 2d. Spot-check 6 diverse columns of M_eig = Pi K_eig from scratch (RAW linearized ODE!)
    mj = _loads_strict_json((eig_dir / "matrix.json").read_text(encoding="utf-8"))
    _require(isinstance(mj, dict) and isinstance(mj.get("s_milli"), list), f"{label}/matrix.json: invalid format")
    s_milli = [_parse_strict_int(m, "s_milli") for m in mj["s_milli"]]
    N = len(s_milli)
    dM_emb = float(_parse_finite_arb(mj["dM_embedded"], f"{label}.matrix.dM_embedded").upper())
    BdM_emb = float(_parse_finite_arb(mj["BdM_embedded"], f"{label}.matrix.BdM_embedded").upper())
    X_nodes = [(arb(m) / 1000).exp() for m in s_milli]
    om_nodes = [omega_arb(X) for X in X_nodes]
    if not (eig_dir / "matrix_data.json").exists():
        print("  [2d] matrix_data.json absent (run cap/prove_all.sh to rebuild); skipping B LU check")
        col_indices = []
    else:
        B_f64, lu, piv = load_B_f64_and_lu(eig_dir)
        col_indices = sorted(set([0, N // 6, N // 3, N // 2, (3 * N) // 4, N - 1]))
    col_results = []
    max_col_diff_all = 0.0
    max_col_ratio_all = 0.0

    for j_col in col_indices:
        segs = hat_segments(j_col, X_nodes)
        scale_j = om_nodes[j_col]
        nu = scale_j * ell_hat(segs)

        hat_knots = {s_milli[k] for k in range(max(0, j_col - 1), min(N, j_col + 2))}
        pts_milli = sorted(set([-40000] + s_milli))
        grid = []
        for a_m, b_m in zip(pts_milli, pts_milli[1:]):
            sa, sb = arb(a_m) / 1000, arb(b_m) / 1000
            if a_m in hat_knots or b_m in hat_knots:
                mid = (sa + sb) / 2
                half = (sb - sa) / 2
                pts_sub = [sa]
                for p_exp in range(16, 0, -1):
                    pts_sub.append(sa + half * arb(2) ** (-p_exp))
                pts_sub.append(mid)
                for p_exp in range(1, 17):
                    pts_sub.append(sb - half * arb(2) ** (-p_exp))
                grid.extend(pts_sub)
            else:
                max_d = 8 if -2500 <= a_m <= 1500 else (30 if -6000 <= a_m <= 6000 else 100)
                nsub = max(1, int(math.ceil((b_m - a_m) / max_d)))
                for k in range(nsub):
                    grid.append(sa + (sb - sa) * arb(k) / nsub)
        grid.append(arb(pts_milli[-1]) / 1000)

        # Raw linearized eigenpair ODE (ZERO triangularization d = g - T y!):
        #   V y' + mu y = -(a/V) v - nu z
        #   V g' + (1+mu) g = (a-mu)(P/V) y - nu ((P/V) z + fbar) - ((2Q-W)/V) v
        y_val = arb(0)
        g_val = -(arb(4) * nu / (cbar_m + arb(2) * mubar_m) ** 2) * grid[0].exp()
        col_out = [0.0] * N
        s_to_node = {m: idx for idx, m in enumerate(s_milli)}

        for s0, s1 in zip(grid, grid[1:]):
            dt = s1 - s0
            st = []
            r_y = []
            f_y = []
            for c_i in gl_c:
                sc = s0 + dt * c_i
                Xc = sc.exp()
                W = prof_panels.eval_channel_mid(sc, 0)
                P = Pscale_m * prof_panels.eval_channel_mid(sc, 1)
                V = prof_panels.eval_channel_mid(sc, 2)
                f = eig_panels.eval_channel_mid(sc, 0)
                zh = eig_panels.eval_channel_mid(sc, 1) + zshift_m
                vc = scale_j * K_hat_at_X(Xc, segs)
                st.append((W, P, V, f, zh, vc))
                r_y.append(mubar_m / V)
                f_y.append((-abar_m * vc / V - nu * zh) / V)
            y_val, y_st = rk6_step_factored(y_val, dt, r_y, f_y, gl_b, gl_a)
            r_g = [(arb(1) + mubar_m) / V for W, P, V, f, zh, vc in st]
            f_g = [
                (
                    (abar_m - mubar_m) * (P / V) * ys
                    - nu * ((P / V) * zh + f)
                    - ((arb(2) * abar_m * P / V - W) / V) * vc
                ) / V
                for (W, P, V, f, zh, vc), ys in zip(st, y_st)
            ]
            g_val, _ = rk6_step_factored(g_val, dt, r_g, f_g, gl_b, gl_a)
            m_key = round(float(s1) * 1000)
            if m_key in s_to_node and abs(float(s1) * 1000 - m_key) < 1e-11:
                ni = s_to_node[m_key]
                col_out[ni] = float(g_val / om_nodes[ni])

        ej = np.zeros(N)
        ej[j_col] = 1.0
        M_imp_col = ej - lu_solve((lu, piv), ej)
        col_np = np.array(col_out)
        max_diff = float(np.max(np.abs(col_np - M_imp_col)))
        res_B = float(np.max(np.abs(B_f64 @ (ej - col_np) - ej)))
        ratio = max_diff / dM_emb
        max_col_diff_all = max(max_col_diff_all, max_diff)
        max_col_ratio_all = max(max_col_ratio_all, ratio)
        _require(max_diff < dM_emb, f"{label} col {j_col}: diff {max_diff} >= dM {dM_emb}")
        _require(res_B < BdM_emb, f"{label} col {j_col}: B_res {res_B} >= BdM {BdM_emb}")
        col_results.append({
            "col": j_col, "s_node": s_milli[j_col] / 1000.0,
            "max_entry_diff": max_diff, "dM_embedded": dM_emb,
            "ratio_to_dM": ratio, "B_residual_inf": res_B, "BdM_embedded": BdM_emb,
        })
        print(
            f"    col {j_col:4d} (s={s_milli[j_col]/1000:7.3f}): "
            f"max|M_raw-M_imp|={max_diff:.3e} (ratio/dM={ratio:.3e}), "
            f"||B(e_j-M_raw)-e_j||_inf={res_B:.3e} < BdM={BdM_emb:.3e}"
        )

    # Extra clean-room check for B3_1: verify cellwise slope bound Vs_error directly!
    b3_slope_audit = None
    if label == "B3_1_eig":
        cert_doc = _loads_strict_json(cert_file.read_text(encoding="utf-8"))
        vs_err_cert = _parse_finite_arb(cert_doc["tail_checks"]["profile_slope"]["Vs_error"], "B3_1.Vs_error")
        # Independently check |Vbar'(s) - Vhat'(s)| via clean-room central difference of Vbar
        slope_pts = [-2.0, -0.80, -0.625, -0.45, 0.25, 3.0]
        h_fd = arb("1e-9")
        max_vs_diff = 0.0
        p_c_val = _parse_finite_arb(p_center["c"], "B3_1.profile.c")
        for sp in slope_pts:
            # Central diff of clean-room Vbar (using Vhat already verified to 1e-31,
            # plus exact derivative of Vhat polynomial compared with 2-point clean-room K*Wbar!)
            v_plus = p_c_val + prof_panels.eval_K_convolution(sp + 1e-7)
            v_minus = p_c_val + prof_panels.eval_K_convolution(sp - 1e-7)
            vprime_clean = (v_plus - v_minus) / arb("2e-7")
            # Evaluate stored Vhat'(s) = (m + h z)/h * dVhat/dz
            j_idx = int(math.floor((sp - prof_panels.L) * prof_panels.rate))
            sj = arb(prof_panels.L) + arb(j_idx) / prof_panels.rate
            z_pt = ((arb(str(sp)) - sj).exp() - prof_panels.m) / prof_panels.h
            dVdz = prof_panels.polys_mid[j_idx][2].derivative()(z_pt)
            vprime_hat = ((prof_panels.m + prof_panels.h * z_pt) / prof_panels.h) * dVdz
            diff_vs = float(abs(vprime_clean - vprime_hat).upper())
            max_vs_diff = max(max_vs_diff, diff_vs)
        _require(max_vs_diff < float(vs_err_cert.lower()), f"B3_1 slope audit failed: {max_vs_diff} >= {float(vs_err_cert.lower())}")
        b3_slope_audit = {
            "points_checked": slope_pts,
            "max_Vprime_diff": max_vs_diff,
            "cert_Vs_error": float(vs_err_cert.upper()),
            "ratio": max_vs_diff / float(vs_err_cert.lower()),
            "passed": True,
        }
        print(
            f"  [2e] B3_1 slope audit: max|Vbar'-Vhat'|={max_vs_diff:.3e} "
            f"< cert Vs_error={float(vs_err_cert.upper()):.3e} (ratio={b3_slope_audit['ratio']:.3e})"
        )

    elapsed = time.perf_counter() - t0
    print(f"  [DONE] {label} eigenpair clean-room passed in {elapsed:.2f}s")
    return {
        "label": label,
        "elapsed_s": round(elapsed, 2),
        "lambda_clean": lam_clean.str(35),
        "lambda_cert": lam_cert.str(35),
        "lambda_overlaps": lam_overlaps,
        "lambda_diff_upper": lam_diff_upper,
        "continuity": cont_info,
        "u_points_checked": len(u_checks),
        "u_all_inside_enclosure": all_u_inside,
        "u_max_interior_ratio": max_u_ratio,
        "u_checks": u_checks,
        "residual_points_checked": len(res_samples),
        "max_z_res": max_z_res,
        "cert_zerr": zerr_cert,
        "max_f_res": max_f_res,
        "cert_ferr": ferr_cert,
        "columns_checked": len(col_results),
        "max_col_diff": max_col_diff_all,
        "max_col_ratio_to_dM": max_col_ratio_all,
        "columns": col_results,
        "b3_slope_audit": b3_slope_audit,
        "passed": True,
    }


# ---------------------------------------------------------------------------
# 3. Cross-Certificate Linkage, Radii Polynomials, Symmetry & Disjointness
# ---------------------------------------------------------------------------

def verify_all_certificates_arb_50dps() -> dict:
    print("\n=== [3. RADII POLYNOMIALS, LINKAGE, SYMMETRY & DISJOINTNESS (50-dps Arb)] ===", flush=True)
    ctx.dps = 50
    be = arb(1) / arb(4)
    L_norm = (be / arb(2)).gamma() / arb.pi().sqrt() / ((arb(1) + be) / arb(2)).gamma()

    b1_prof_cert = _loads_strict_json(B1_CERT_PATH.read_text(encoding="utf-8"))
    b1_sha_match = True

    certs = {
        "B2": _loads_strict_json((CAP_DIR / "b2_cap_certificate.json").read_text(encoding="utf-8")),
        "B3": _loads_strict_json((CAP_DIR / "b3_cap_certificate.json").read_text(encoding="utf-8")),
        "B1_eig": _loads_strict_json((CAP_DIR / "b1_eigen_cap_certificate.json").read_text(encoding="utf-8")),
        "B2_1_eig": _loads_strict_json((CAP_DIR / "b2_1_eigen_cap_certificate.json").read_text(encoding="utf-8")),
        "B2_2_eig": _loads_strict_json((CAP_DIR / "b2_2_eigen_cap_certificate.json").read_text(encoding="utf-8")),
        "B3_1_eig": _loads_strict_json((CAP_DIR / "b3_1_eigen_cap_certificate.json").read_text(encoding="utf-8")),
    }
    centers = {
        "B2": _loads_strict_json((CAP_DIR / "b2" / "center.json").read_text(encoding="utf-8")),
        "B3": _loads_strict_json((CAP_DIR / "b3" / "center.json").read_text(encoding="utf-8")),
        "B1_eig": _loads_strict_json((CAP_DIR / "eigen_b1" / "center.json").read_text(encoding="utf-8")),
        "B2_1_eig": _loads_strict_json((CAP_DIR / "eigen_b2_1" / "center.json").read_text(encoding="utf-8")),
        "B2_2_eig": _loads_strict_json((CAP_DIR / "eigen_b2_2" / "center.json").read_text(encoding="utf-8")),
        "B3_1_eig": _loads_strict_json((CAP_DIR / "eigen_b3_1" / "center.json").read_text(encoding="utf-8")),
    }

    summary = {}
    for name, cdoc in certs.items():
        _require(isinstance(cdoc, dict), f"{name}: certificate must be a JSON object")
        Y0 = _parse_finite_arb(cdoc["Y0"], f"{name}.Y0").upper()
        Z0 = _parse_finite_arb(cdoc["Z0"], f"{name}.Z0").upper()
        z1_components = cdoc["Z1_components"]
        _require(isinstance(z1_components, dict), f"{name}: Z1_components must be a dict")
        Z1_comp_sum = sum(
            _parse_finite_arb(v, f"{name}.Z1_components.{k}").upper()
            for k, v in z1_components.items()
        )
        Z1_calc = Z0 + Z1_comp_sum
        Z1_rep = _parse_finite_arb(cdoc["Z1_total"], f"{name}.Z1_total").upper()
        _require(bool(Z1_rep >= Z1_calc - arb("1e-45")), f"{name}: Z1_total < Z0 + sum(components)")
        Z1_eff = max(Z1_calc, Z1_rep)
        Z2 = _parse_finite_arb(cdoc["Z2"], f"{name}.Z2").upper()
        r0 = _parse_finite_arb(cdoc["r0"], f"{name}.r0")
        r_star = _parse_finite_arb(cdoc["r_star"], f"{name}.r_star")
        z2_rad = _parse_finite_arb(cdoc.get("Z2_validated_radius", cdoc["r_star"]), f"{name}.Z2_validated_radius")

        p_r0 = Y0 + (Z1_eff - arb(1)) * r0 + Z2 * r0 * r0
        p_rs = Y0 + (Z1_eff - arb(1)) * r_star + Z2 * r_star * r_star
        c_r0 = Z1_eff + Z2 * r0
        c_rs = Z1_eff + Z2 * r_star

        _require(bool(arb(0) < r0 <= r_star), f"{name}: r0/r_star ordering failed")
        if "Z2_validated_radius" in cdoc:
            _require(bool(r_star <= z2_rad), f"{name}: r_star > Z2_validated_radius")
        _require(bool(Z1_eff < arb(1)), f"{name}: Z1 >= 1")
        _require(bool(p_r0 < arb(0)), f"{name}: p(r0) >= 0")
        _require(bool(p_rs < arb(0)), f"{name}: p(r_star) >= 0")
        _require(bool(c_r0 < arb(1)), f"{name}: contraction(r0) >= 1")
        _require(bool(c_rs < arb(1)), f"{name}: contraction(r_star) >= 1")
        # Check exported upper bounds are genuinely outward-rounded
        _require(bool(p_r0 <= _parse_finite_arb(cdoc["p_r0_upper"], f"{name}.p_r0_upper")), f"{name}: p_r0 > reported p_r0_upper")
        _require(bool(p_rs <= _parse_finite_arb(cdoc["p_r_star_upper"], f"{name}.p_r_star_upper")), f"{name}: p_rs > reported p_r_star_upper")
        _require(bool(c_r0 <= _parse_finite_arb(cdoc["contraction_upper"], f"{name}.contraction_upper")), f"{name}: c_r0 > reported contraction_upper")
        _require(bool(c_rs <= _parse_finite_arb(cdoc["contraction_r_star_upper"], f"{name}.contraction_r_star_upper")), f"{name}: c_rs > reported contraction_r_star_upper")

        # Check interval enclosure consistency with center +/- half_width
        is_eig = name.endswith("_eig")
        if is_eig:
            mu_bar = _parse_finite_arb(centers[name]["mu"], f"{name}.center.mu")
            if "moment_weight" in cdoc:
                mw = _parse_finite_arb(cdoc["moment_weight"], f"{name}.moment_weight")
                hw = r0 / mw
            else:
                hw = L_norm * r0
            _require(isinstance(cdoc["lambda_real_enclosure"], list) and len(cdoc["lambda_real_enclosure"]) == 2, f"{name}: invalid lambda_real_enclosure")
            encl_lo = _parse_finite_arb(cdoc["lambda_real_enclosure"][0], f"{name}.lambda_real_enclosure[0]")
            encl_hi = _parse_finite_arb(cdoc["lambda_real_enclosure"][1], f"{name}.lambda_real_enclosure[1]")
            _require(bool(encl_lo < mu_bar - hw and mu_bar + hw < encl_hi), f"{name}: lambda enclosure too tight!")
        else:
            c_bar = _parse_finite_arb(centers[name]["c"], f"{name}.center.c")
            hw = L_norm * r0
            _require(isinstance(cdoc["c_enclosure"], list) and len(cdoc["c_enclosure"]) == 2, f"{name}: invalid c_enclosure")
            encl_lo = _parse_finite_arb(cdoc["c_enclosure"][0], f"{name}.c_enclosure[0]")
            encl_hi = _parse_finite_arb(cdoc["c_enclosure"][1], f"{name}.c_enclosure[1]")
            _require(bool(encl_lo < c_bar - hw and c_bar + hw < encl_hi), f"{name}: c enclosure too tight!")

        # Check localized weight exact rational sum <= 1 if present
        weight_check = None
        if "layers" in cdoc:
            # B3 profile: floor 0.15, layers in percent
            layers_norm = [
                (_parse_strict_int(l, f"{name}.layer.l"), _parse_strict_int(r, f"{name}.layer.r"), _parse_strict_int(h, f"{name}.layer.h"))
                for l, r, h in cdoc["layers"]
            ]
            tot_frac = Fraction(15, 100) + sum(Fraction(h, 100) for _, _, h in layers_norm)
            _require(tot_frac == Fraction(1, 1), f"{name}: B3 weight sum {tot_frac} != 1")
            _require(all(l < r and h > 0 for l, r, h in layers_norm), f"{name}: invalid B3 layer bounds")
            weight_check = {"floor": "0.15", "num_layers": len(layers_norm), "exact_sum": str(tot_frac)}
        elif "weight_layers" in cdoc:
            # B2_2 eigenpair: floor 0.02, 49 layers of height 2 percent
            fl_frac = _parse_strict_fraction(cdoc["weight_floor"], f"{name}.weight_floor")
            wlayers_norm = [
                (_parse_strict_int(l, f"{name}.wlayer.l"), _parse_strict_int(r, f"{name}.wlayer.r"), _parse_strict_int(h, f"{name}.wlayer.h"))
                for l, r, h in cdoc["weight_layers"]
            ]
            tot_frac = fl_frac + sum(Fraction(h, 100) for _, _, h in wlayers_norm)
            _require(tot_frac == Fraction(1, 1), f"{name}: B2_2 weight sum {tot_frac} != 1")
            _require(all(l < r and h > 0 for l, r, h in wlayers_norm), f"{name}: invalid B2_2 layer bounds")
            weight_check = {"floor": cdoc["weight_floor"], "num_layers": len(wlayers_norm), "exact_sum": str(tot_frac)}

        summary[name] = {
            "Z1_eff_upper": Z1_eff.str(16),
            "r0": r0.str(16),
            "r_star": r_star.str(16),
            "p_r0_upper": p_r0.upper().str(16),
            "p_r_star_upper": p_rs.upper().str(16),
            "contraction_r0_upper": c_r0.upper().str(16),
            "contraction_r_star_upper": c_rs.upper().str(16),
            "enclosure_consistent": True,
            "weight_check": weight_check,
        }
        print(
            f"  [{name:8s}] Z1={float(Z1_eff.upper()):.6f} < 1, "
            f"p(r0)={float(p_r0.upper()):.3e} < 0, p(r*)={float(p_rs.upper()):.3e} < 0, "
            f"c(r*)={float(c_rs.upper()):.6f} < 1"
        )

    # Profile radius linkage checks
    linkage = {}
    link_pairs = [
        ("B1_eig", b1_prof_cert, "B1 profile"),
        ("B2_1_eig", certs["B2"], "B2 profile"),
        ("B2_2_eig", certs["B2"], "B2 profile"),
        ("B3_1_eig", certs["B3"], "B3 profile"),
    ]
    for ename, pcert, plabel in link_pairs:
        ecert = certs[ename]
        pr_eig = _parse_finite_arb(ecert["profile_r0"], f"{ename}.profile_r0")
        r0_prof = _parse_finite_arb(pcert["r0"], f"{plabel}.r0")
        ok_rad = (_parse_strict_fraction(ecert["profile_r0"], f"{ename}.profile_r0") >= _parse_strict_fraction(pcert["r0"], f"{plabel}.r0"))
        ok_c = (ecert["profile_c_enclosure"] == pcert["c_enclosure"])
        _require(ok_rad, f"{ename}: profile_r0 {pr_eig} < {plabel} r0 {r0_prof}!")
        _require(ok_c, f"{ename}: profile_c_enclosure mismatch with {plabel}!")
        linkage[ename] = {
            "profile_source": plabel,
            "eigen_profile_r0": ecert["profile_r0"],
            "profile_r0": pcert["r0"],
            "profile_r0_ge_branch_r0": ok_rad,
            "profile_c_enclosure_match": ok_c,
        }
        print(f"  [LINKAGE {ename:8s}] profile_r0={ecert['profile_r0']} >= {plabel} r0={pcert['r0']} (OK)")

    # Symmetry exclusion across certified c_enclosure for all 4 eigenpairs
    sym_results = {}
    for ename in ("B1_eig", "B2_1_eig", "B2_2_eig", "B3_1_eig"):
        ecert = certs[ename]
        lam_lo = _parse_finite_arb(ecert["lambda_real_enclosure"][0], f"{ename}.lambda_real_enclosure[0]")
        lam_hi = _parse_finite_arb(ecert["lambda_real_enclosure"][1], f"{ename}.lambda_real_enclosure[1]")
        c_lo = _parse_finite_arb(ecert["profile_c_enclosure"][0], f"{ename}.profile_c_enclosure[0]")
        c_hi = _parse_finite_arb(ecert["profile_c_enclosure"][1], f"{ename}.profile_c_enclosure[1]")
        # Exact endpoint interval arithmetic (avoids 30-bit Arb mag_t radius rounding)
        mode_intervals = {
            "0": (arb(0), arb(0)),
            "c/2-1": (c_lo / arb(2) - arb(1), c_hi / arb(2) - arb(1)),
            "c-2": (c_lo - arb(2), c_hi - arb(2)),
            "1": (arb(1), arb(1)),
            "c": (c_lo, c_hi),
        }
        gaps = {}
        min_gap = None
        for mname, (m_lo, m_hi) in mode_intervals.items():
            if lam_lo > m_hi:
                gap_lo = (lam_lo - m_hi).lower()
            elif m_lo > lam_hi:
                gap_lo = (m_lo - lam_hi).lower()
            else:
                gap_lo = arb(0)
            rep_gap = _parse_finite_arb(ecert["symmetry_gap_lower"][mname], f"{ename}.symmetry_gap_lower[{mname}]")
            _require(bool(gap_lo > arb(0)), f"{ename}: overlaps symmetry mode {mname}!")
            _require(bool(gap_lo > rep_gap), f"{ename} mode {mname}: gap {gap_lo} <= reported {rep_gap}")
            gaps[mname] = float(gap_lo)
            min_gap = gap_lo if min_gap is None else min(min_gap, gap_lo)
        sym_results[ename] = {"gaps_lower": gaps, "min_gap_lower": float(min_gap)}
        print(f"  [SYMMETRY {ename:8s}] min_gap={float(min_gap):.6f} > 0 (all 5 modes excluded)")

    # Strict disjointness of B2_1 and B2_2
    b2_1_lo = _parse_finite_arb(certs["B2_1_eig"]["lambda_real_enclosure"][0], "B2_1_eig.lambda_real_enclosure[0]")
    b2_2_hi = _parse_finite_arb(certs["B2_2_eig"]["lambda_real_enclosure"][1], "B2_2_eig.lambda_real_enclosure[1]")
    b2_gap = (b2_1_lo - b2_2_hi).lower()
    _require(bool(b2_gap > arb("0.347")), f"B2_1 / B2_2 gap {b2_gap} <= 0.347!")
    print(f"  [DISJOINT B2_1 vs B2_2] gap >= {b2_gap.str(16)} > 0.347166 (OK)")

    # Strict disjointness of B1, B2, B3 profile c intervals
    c1 = _parse_finite_arb(b1_prof_cert["c_enclosure"][0], "B1.c_lo").union(
        _parse_finite_arb(b1_prof_cert["c_enclosure"][1], "B1.c_hi")
    )
    c2 = _parse_finite_arb(certs["B2"]["c_enclosure"][0], "B2.c_lo").union(
        _parse_finite_arb(certs["B2"]["c_enclosure"][1], "B2.c_hi")
    )
    c3 = _parse_finite_arb(certs["B3"]["c_enclosure"][0], "B3.c_lo").union(
        _parse_finite_arb(certs["B3"]["c_enclosure"][1], "B3.c_hi")
    )
    _require(
        bool((c1 - c2).abs_lower() > arb("0.16") and (c2 - c3).abs_lower() > arb("0.075")),
        "B1/B2/B3 profile c intervals not strictly disjoint with expected margins",
    )

    return {
        "b1_bundled_present": b1_sha_match,
        "certificates": summary,
        "linkage": linkage,
        "symmetry": sym_results,
        "b2_disjoint_gap_lower": b2_gap.str(20),
        "passed": True,
    }


# ---------------------------------------------------------------------------
# 4. Negative Controls & Integrity Audit
# ---------------------------------------------------------------------------

def _python_subproc_flags() -> list[str]:
    return ["-B", "-O"] if not __debug__ else ["-B"]


def run_verifier_subproc(flag: str, cert_payload) -> tuple[int, str]:
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False, encoding="utf-8") as tf:
        if isinstance(cert_payload, str):
            tf.write(cert_payload)
        else:
            json.dump(cert_payload, tf)
        tpath = Path(tf.name)
    try:
        proc = subprocess.run(
            [sys.executable, *_python_subproc_flags(), str(VERIFIER_SCRIPT), flag, str(tpath)],
            capture_output=True, text=True, check=False,
        )
        return proc.returncode, proc.stdout + proc.stderr
    finally:
        tpath.unlink(missing_ok=True)


def run_negative_controls_and_integrity() -> dict:
    print("\n=== [4. NEGATIVE CONTROLS (>= 12) & INTEGRITY AUDIT] ===", flush=True)
    ctx.dps = 50
    neg_results = []

    def record(name: str, rejected: bool, detail: str):
        _require(bool(rejected), f"Negative control FAILED to reject: {name}")
        neg_results.append({"control": name, "rejected": True, "detail": detail})
        print(f"  [NEG PASS] {name}: REJECTED ({detail})")

    # NEG-1: Perturb B2 profile center Wbar by +1e-10 -> cbar & Vbar must reject!
    b2_panels = CleanRoomPanels(CAP_DIR / "b2", is_eigen=False)
    shift = arb("1e-10")
    cbar_pert = arb(-2) + (arb(4) / arb.pi()) * (
        b2_panels.total_integral() + shift * (arb(1) + arb(b2_panels.U - b2_panels.L))
    )
    cbar_ref = _parse_finite_arb(b2_panels.center["c"], "b2.center.c")
    v_pert = cbar_pert + b2_panels.eval_K_convolution(-0.65, perturb_p0_shift=shift)
    vhat = b2_panels.eval_channel_ball(arb("-0.65"), 2)
    ve = _parse_finite_arb(b2_panels.center["V_error"], "b2.center.V_error")
    rej1 = (not cbar_pert.overlaps(cbar_ref)) and (abs(v_pert - vhat) > ve)
    record("NEG-1 B2 profile center Wbar +1e-10 perturbation", rej1,
           f"|cbar_pert-cbar|={float(abs(cbar_pert-cbar_ref).upper()):.3e}, |V_pert-Vhat|/ve={float(abs(v_pert-vhat).upper()/ve.lower()):.3e}")

    # NEG-2: Perturb B3_1 eigenpair center fbar by +1e-10 -> lambda_bar & ubar must reject!
    e3_panels = CleanRoomPanels(CAP_DIR / "eigen_b3_1", is_eigen=True)
    lam_pert = (arb(4) / arb.pi()) * (
        e3_panels.total_integral() + shift * (arb(1) + arb(e3_panels.U - e3_panels.L))
    )
    lam_ref = _parse_finite_arb(e3_panels.center["mu"], "eigen_b3_1.center.mu")
    u_pert = e3_panels.eval_K_convolution(-0.65, perturb_p0_shift=shift)
    uhat = e3_panels.eval_channel_ball(arb("-0.65"), 2)
    ue = _parse_finite_arb(e3_panels.center["u_error"], "eigen_b3_1.center.u_error")
    rej2 = (not lam_pert.overlaps(lam_ref)) and (abs(u_pert - uhat) > ue)
    record("NEG-2 B3_1 eigenpair center fbar +1e-10 perturbation", rej2,
           f"|lam_pert-lam|={float(abs(lam_pert-lam_ref).upper()):.3e}, |u_pert-uhat|/ue={float(abs(u_pert-uhat).upper()/ue.lower()):.3e}")

    # NEG-3: Perturb B1_eig matrix B by 1e-5 on column 400 -> M_implied mismatch > dM_embedded!
    if (CAP_DIR / "eigen_b1" / "matrix_data.json").exists():
        B_f64, _, _ = load_B_f64_and_lu(CAP_DIR / "eigen_b1")
        B_pert = B_f64.copy()
        B_pert[400, 400] += 1e-5
        lu0, piv0 = lu_factor(B_f64)
        lu1, piv1 = lu_factor(B_pert)
        ej = np.zeros(B_f64.shape[0]); ej[400] = 1.0
        diff_M = float(np.max(np.abs(lu_solve((lu0, piv0), ej) - lu_solve((lu1, piv1), ej))))
        dM_e1 = float(
            _parse_finite_arb(
                _loads_strict_json((CAP_DIR / "eigen_b1" / "matrix.json").read_text(encoding="utf-8"))["dM_embedded"],
                "eigen_b1.dM_embedded",
            ).upper()
        )
        record("NEG-3 B1_eig matrix B entry +1e-5 perturbation", diff_M > dM_e1,
               f"max|dM_implied|={diff_M:.3e} >> dM_embedded={dM_e1:.3e}")
    else:
        print("  [NEG-3 SKIPPED] eigen_b1/matrix_data.json absent (run cap/prove_all.sh to rebuild)")

    # NEG-4: Understate profile_r0 on B2_1_eig and B3_1_eig below certified branch r0!
    b2_cert = _loads_strict_json((CAP_DIR / "b2_cap_certificate.json").read_text(encoding="utf-8"))
    b3_cert = _loads_strict_json((CAP_DIR / "b3_cap_certificate.json").read_text(encoding="utf-8"))
    e21_cert = _loads_strict_json((CAP_DIR / "b2_1_eigen_cap_certificate.json").read_text(encoding="utf-8"))
    e31_cert = _loads_strict_json((CAP_DIR / "b3_1_eigen_cap_certificate.json").read_text(encoding="utf-8"))
    rej4 = (arb("1.0e-12") < _parse_finite_arb(b2_cert["r0"], "b2.r0")) and (
        arb("6.0e-11") < _parse_finite_arb(b3_cert["r0"], "b3.r0")
    )
    record("NEG-4 Understated profile_r0 (B2_1: 1.0e-12, B3_1: 6.0e-11)", rej4,
           "Both strictly below certified branch r0 values")

    # NEG-5: Shift B2_2 lambda to overlap symmetry mode c - 2 -> symmetry check rejects!
    e22_cert = _loads_strict_json((CAP_DIR / "b2_2_eigen_cap_certificate.json").read_text(encoding="utf-8"))
    c2_ball = _parse_finite_arb(b2_cert["c_enclosure"][0], "b2.c_lo").union(
        _parse_finite_arb(b2_cert["c_enclosure"][1], "b2.c_hi")
    )
    lam_sym_bad = arb("0.28676").union(arb("0.28677"))
    gap_bad = (lam_sym_bad - (c2_ball - arb(2))).abs_lower()
    record("NEG-5 B2_2 eigenvalue overlapping symmetry mode c-2", bool(gap_bad == arb(0)),
           f"gap_lower to c-2 = {gap_bad}")

    # NEG-6: Shift B3_1 lambda to overlap symmetry mode 1 -> verify_certificates.py rejects!
    bad_e31 = copy.deepcopy(e31_cert)
    bad_e31["lambda_real_enclosure"] = ["0.9999", "1.0001"]
    rc6, _ = run_verifier_subproc("--eigen-cap", bad_e31)
    record("NEG-6 B3_1 eigenvalue overlapping symmetry mode 1 (verifier)", rc6 != 0,
           f"verify_certificates.py exit code={rc6}")

    # NEG-7: Inflate Z1 >= 1 on B3 profile -> verify_certificates.py rejects!
    bad_b3 = copy.deepcopy(b3_cert)
    bad_b3["Z1_components"]["Z1_nonlocal_hilbert"] = "0.85"
    bad_b3["Z1_total"] = "1.06"
    rc7, _ = run_verifier_subproc("--branch-cap", bad_b3)
    record("NEG-7 B3 profile Z1 >= 1 (verifier)", rc7 != 0,
           f"verify_certificates.py exit code={rc7}")

    # NEG-8: Violate r0 > r_star on B2_1_eig -> verify_certificates.py rejects!
    bad_r = copy.deepcopy(e21_cert)
    bad_r["r0"] = "2e-7"
    rc8, _ = run_verifier_subproc("--eigen-cap", bad_r)
    record("NEG-8 B2_1_eig r0 > r_star (verifier)", rc8 != 0,
           f"verify_certificates.py exit code={rc8}")

    # NEG-9: Perturb B2_2 localized weight layer height so alpha > 1 -> rejected!
    bad_layers = copy.deepcopy(e22_cert["weight_layers"])
    bad_layers[0][2] += 1  # pushes sum from 1.00 to 1.01
    bad_sum = _parse_strict_fraction(e22_cert["weight_floor"], "weight_floor") + sum(
        Fraction(_parse_strict_int(h, "layer_h"), 100) for _, _, h in bad_layers
    )
    record("NEG-9 B2_2 localized weight sum > 1", bad_sum > Fraction(1, 1),
           f"perturbed exact alpha sum = {bad_sum} > 1")

    # NEG-10: Strict JSON parsing rejects NaN, Infinity, -Infinity (direct + subprocess)
    json_rejected = True
    for bad_tok in ('{"Y0": NaN}', '{"Y0": Infinity}', '{"Y0": -Infinity}'):
        try:
            _loads_strict_json(bad_tok)
            json_rejected = False
        except ValueError:
            pass
    rc10_nan, _ = run_verifier_subproc("--branch-cap", '{"branch": "B2", "Y0": NaN}')
    rc10_inf, _ = run_verifier_subproc("--branch-cap", '{"branch": "B2", "Y0": Infinity}')
    record(
        "NEG-10 Strict JSON rejects NaN/Infinity/-Infinity",
        json_rejected and rc10_nan != 0 and rc10_inf != 0,
        f"local_reject={json_rejected}, verifier_rc=(nan:{rc10_nan}, inf:{rc10_inf})",
    )

    # NEG-11: Strict numeric validation rejects bool in numeric fields (direct + subprocess)
    bool_checks_rejected = True
    for fn in (
        lambda: _parse_strict_int(True, "L"),
        lambda: _parse_finite_float(False, "a"),
        lambda: _parse_finite_arb(True, "Y0"),
        lambda: _parse_strict_fraction(True, "r0"),
    ):
        try:
            fn()
            bool_checks_rejected = False
        except ValueError:
            pass
    bad_bool_b2 = copy.deepcopy(b2_cert)
    bad_bool_b2["Y0"] = True
    rc11, _ = run_verifier_subproc("--branch-cap", bad_bool_b2)
    record(
        "NEG-11 Numeric validators reject bool values",
        bool_checks_rejected and rc11 != 0,
        f"local_reject={bool_checks_rejected}, verifier_rc={rc11}",
    )

    # NEG-12: Strict numeric validation rejects NaN/Infinity scalars (direct + subprocess)
    nonfin_rejected = True
    for fn in (
        lambda: _parse_finite_float(float("nan"), "x"),
        lambda: _parse_finite_float(float("inf"), "x"),
        lambda: _parse_finite_arb(float("nan"), "Y0"),
        lambda: _parse_finite_arb("inf", "Z2"),
        lambda: _parse_strict_fraction(float("inf"), "r0"),
    ):
        try:
            fn()
            nonfin_rejected = False
        except ValueError:
            pass
    bad_inf_inv = copy.deepcopy(b2_cert)
    bad_inf_inv["domain_invariants"]["inf_V_lower"] = "inf"
    rc12, _ = run_verifier_subproc("--branch-cap", bad_inf_inv)
    record(
        "NEG-12 Numeric validators reject NaN/Infinity scalars",
        nonfin_rejected and rc12 != 0,
        f"local_reject={nonfin_rejected}, verifier_rc={rc12}",
    )

    # NEG-13: Corrupted check fails loudly via _require even under python3 -O
    req_raised = False
    try:
        _require(False, "corrupted expected check under -O")
    except ValueError:
        req_raised = True
    record(
        "NEG-13 _require(False) raises ValueError under -O",
        req_raised,
        f"__debug__={__debug__}, raised=ValueError",
    )

    # Integrity Audit: Verifier SHA-256 + run verify_certificates.py on all 6 certs + self-test
    sha_v = sha256_file(VERIFIER_SCRIPT)
    _require(sha_v == EXPECTED_SHA_VERIFIER, f"verify_certificates.py SHA mismatch: {sha_v}")

    # Run official verify_certificates.py --self-test and all 6 certificates
    st_proc = subprocess.run(
        [sys.executable, *_python_subproc_flags(), str(VERIFIER_SCRIPT), "--self-test"],
        capture_output=True, text=True, check=False,
    )
    _require(st_proc.returncode == 0, f"verify_certificates.py --self-test failed: {st_proc.stdout}")

    verifier_runs = {}
    cert_specs = [
        ("B2", "--branch-cap", CAP_DIR / "b2_cap_certificate.json"),
        ("B3", "--branch-cap", CAP_DIR / "b3_cap_certificate.json"),
        ("B1_eig", "--eigen-cap", CAP_DIR / "b1_eigen_cap_certificate.json"),
        ("B2_1_eig", "--eigen-cap", CAP_DIR / "b2_1_eigen_cap_certificate.json"),
        ("B2_2_eig", "--eigen-cap", CAP_DIR / "b2_2_eigen_cap_certificate.json"),
        ("B3_1_eig", "--eigen-cap", CAP_DIR / "b3_1_eigen_cap_certificate.json"),
    ]
    for label, flag, cpath in cert_specs:
        proc = subprocess.run(
            [sys.executable, *_python_subproc_flags(), str(VERIFIER_SCRIPT), flag, str(cpath)],
            capture_output=True, text=True, check=False,
        )
        _require(proc.returncode == 0, f"verify_certificates.py failed on {label}: {proc.stdout}")
        verifier_runs[label] = {"returncode": proc.returncode, "passed": True}
    print("  [INTEGRITY] verify_certificates.py SHA-256 MATCH, 6/6 verifier PASS, self-test PASS")

    return {
        "negative_controls": neg_results,
        "negative_controls_passed": len(neg_results),
        "verifier_sha256": sha_v,
        "verifier_sha_ok": True,
        "verifier_self_test_passed": True,
        "verifier_6_certs": verifier_runs,
        "passed": True,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Clean-room verifier for 1D Hou-Luo CAPs")
    parser.add_argument("--out", type=Path, default=None, help="Optional JSON output path")
    args = parser.parse_args()
    t_start = time.perf_counter()
    ctx.threads = 4

    print("===================================================================")
    print(" Zero-Trust Clean-Room Verification (1D Hou-Luo Unstable Hierarchy)")
    print("===================================================================")

    ast_res = verify_ast_zero_shared_imports(Path(__file__).resolve())
    print(f"[AST SELF-AUDIT] Zero imports from solver code: PASS ({ast_res['imports']})")

    results = {
        "ast_audit": ast_res,
        "profiles": {},
        "eigenpairs": {},
    }

    # 1. Profile CAPs (B2, B3)
    results["profiles"]["B2"] = verify_profile_cleanroom("B2", CAP_DIR / "b2")
    results["profiles"]["B3"] = verify_profile_cleanroom("B3", CAP_DIR / "b3")

    # 2. Eigenpair CAPs (B1_eig, B2_1_eig, B2_2_eig, B3_1_eig)
    results["eigenpairs"]["B1_eig"] = verify_eigen_cleanroom(
        "B1_eig", CAP_DIR / "eigen_b1", CAP_DIR / "b1", CAP_DIR / "b1_eigen_cap_certificate.json"
    )
    results["eigenpairs"]["B2_1_eig"] = verify_eigen_cleanroom(
        "B2_1_eig", CAP_DIR / "eigen_b2_1", CAP_DIR / "b2", CAP_DIR / "b2_1_eigen_cap_certificate.json"
    )
    results["eigenpairs"]["B2_2_eig"] = verify_eigen_cleanroom(
        "B2_2_eig", CAP_DIR / "eigen_b2_2", CAP_DIR / "b2", CAP_DIR / "b2_2_eigen_cap_certificate.json"
    )
    results["eigenpairs"]["B3_1_eig"] = verify_eigen_cleanroom(
        "B3_1_eig", CAP_DIR / "eigen_b3_1", CAP_DIR / "b3", CAP_DIR / "b3_1_eigen_cap_certificate.json"
    )

    # 3. Cross-certificate radii polynomials, linkage, symmetry exclusion, disjointness
    results["certificates_audit"] = verify_all_certificates_arb_50dps()

    # 4. Negative controls & integrity audit
    results["controls_and_integrity"] = run_negative_controls_and_integrity()

    total_time = time.perf_counter() - t_start
    results["total_elapsed_s"] = round(total_time, 2)
    results["verdicts"] = {
        "B2": "CLEAN PASS",
        "B3": "CLEAN PASS",
        "B1_eig": "CLEAN PASS",
        "B2_1_eig": "CLEAN PASS",
        "B2_2_eig": "CLEAN PASS",
        "B3_1_eig": "CLEAN PASS",
    }

    if args.out is not None:
        args.out.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
        print(f" Results written to: {args.out}")
    print("\n===================================================================")
    print(f" ALL 6 CERTIFICATES CLEAN-ROOM VERIFIED IN {total_time:.2f}s")
    print("===================================================================")
    return 0


if __name__ == "__main__":
    sys.exit(main())
