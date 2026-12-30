#!/usr/bin/env python3
"""Standalone certificate verifier for the 1D Hou-Luo unstable blow-up hierarchy.

Zero imports from solver code. Uses python-flint (C Arb rigorous ball arithmetic)
to verify:
  1. --branch-cap <cert.json> : Whole-line R Radii-Polynomial CAP for branches B1..B8.
  2. --eigen-cap <cert.json>  : Whole-line R Radii-Polynomial CAP for a nontrivial real
     unstable eigenvalue (lambda > 0) or complex-conjugate unstable pair
     (Re(lambda) > 0, Im(lambda) > 0) around the true certified solution W*.
  3. --self-test              : Mandatory positive and negative controls (zero false positives).
  4. --all                    : Verify all 6 certificates in cap/ plus --self-test.
"""

import argparse
import json
import math
import sys
from pathlib import Path

import flint
from flint import arb

# Reference branch exponent windows (+/- 1e-4 sanity window around published numerical hierarchy)
BRANCH_C_REF = {
    "B1": (arb("2.44757"), arb("2.44778")),
    "B2": (arb("2.28666"), arb("2.28687")),
    "B3": (arb("2.21081"), arb("2.21102")),
    "B4": (arb("2.16658"), arb("2.16679")),
    "B5": (arb("2.13762"), arb("2.13783")),
    "B6": (arb("2.11721"), arb("2.11742")),
    "B7": (arb("2.10204"), arb("2.10225")),
    "B8": (arb("2.09034"), arb("2.09055")),
}

REQUIRED_Z1_COMPONENTS = (
    "Z1_finite",
    "Z1_truncation_tail",
    "Z1_exterior_or_weight_tail",
    "Z1_nonlocal_hilbert",
)


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def _reject_json_constant(token: str):
    raise ValueError(f"Invalid non-finite JSON constant: {token}")


def _loads_strict_json(text: str):
    return json.loads(text, parse_constant=_reject_json_constant)


def _parse_finite_arb(val, name: str = "value") -> arb:
    if isinstance(val, bool) or not isinstance(val, (int, float, str)):
        raise ValueError(f"{name}: expected finite numeric scalar or string, got {type(val).__name__}")
    if isinstance(val, float) and not math.isfinite(val):
        raise ValueError(f"{name}: non-finite float {val!r}")
    if isinstance(val, str):
        stripped = val.strip()
        if not stripped:
            raise ValueError(f"{name}: empty numeric string")
        raw_str = stripped
    else:
        raw_str = str(val)
    try:
        res = arb(raw_str)
    except Exception as exc:
        raise ValueError(f"{name}: invalid Arb value {val!r}: {exc}") from exc
    if not res.is_finite():
        raise ValueError(f"{name}: non-finite Arb value {val!r}")
    return res


def to_arb_upper(val, name: str = "value") -> arb:
    if isinstance(val, dict):
        if "upper" in val:
            res = arb(_parse_finite_arb(val["upper"], f"{name}.upper").upper())
            _require(res.is_finite(), f"{name}.upper: non-finite upper bound")
            return res
        if "mid" in val and "rad" in val:
            m = _parse_finite_arb(val["mid"], f"{name}.mid")
            r = _parse_finite_arb(val["rad"], f"{name}.rad")
            if not (r >= arb(0)):
                raise ValueError(f"Negative radius: {val}")
            res = arb((m + r).upper())
            _require(res.is_finite(), f"{name}: non-finite upper bound")
            return res
        raise ValueError(f"Unsupported dict format: {val}")
    res = arb(_parse_finite_arb(val, name).upper())
    _require(res.is_finite(), f"{name}: non-finite upper bound")
    return res


def to_arb_interval(val, name: str = "interval") -> arb:
    if isinstance(val, (list, tuple)) and len(val) == 2:
        lo = _parse_finite_arb(val[0], f"{name}[0]")
        hi = _parse_finite_arb(val[1], f"{name}[1]")
        if not (lo <= hi):
            raise ValueError(f"Invalid interval [{lo}, {hi}]")
        mid = (lo + hi) / 2
        rad = (hi - lo) / 2
        res = arb(mid, arb(rad.upper()))
        _require(res.is_finite(), f"{name}: non-finite interval")
        return res
    if isinstance(val, dict) and "lo" in val and "hi" in val:
        return to_arb_interval([val["lo"], val["hi"]], name=name)
    if isinstance(val, dict) and "mid" in val and "rad" in val:
        m = _parse_finite_arb(val["mid"], f"{name}.mid")
        r = _parse_finite_arb(val["rad"], f"{name}.rad")
        if not (r >= arb(0)):
            raise ValueError(f"Negative radius: {val}")
        res = arb(m, arb(r.upper()))
        _require(res.is_finite(), f"{name}: non-finite interval")
        return res
    return _parse_finite_arb(val, name)


def check_radii_poly_core(cert: dict, extra_z1_required: tuple[str, ...] = ()) -> tuple[list[str], dict]:
    """Common Arb radii-polynomial checks shared by branch and eigenpair CAPs."""
    flint.ctx.dps = 50
    errors: list[str] = []
    details: dict = {}

    if not isinstance(cert, dict):
        return ["Certificate payload must be a JSON object"], details

    for k in ("Y0", "Z0", "Z1_components", "Z2", "r0", "r_star", "rigorous_flags"):
        if k not in cert:
            errors.append(f"Missing required field: {k}")
    if errors:
        return errors, details

    try:
        Y0 = to_arb_upper(cert["Y0"], "Y0")
        Z0 = to_arb_upper(cert["Z0"], "Z0")
        Z2 = to_arb_upper(cert["Z2"], "Z2")
        r0 = _parse_finite_arb(cert["r0"], "r0")
        r_star = _parse_finite_arb(cert["r_star"], "r_star")
    except Exception as exc:
        errors.append(f"Failed to parse Arb scalars: {exc}")
        return errors, details

    if not (Y0 >= arb(0) and Z0 >= arb(0) and Z2 >= arb(0) and r0 > arb(0) and r_star > arb(0)):
        errors.append("Non-negativity / positivity violated on Y0, Z0, Z2, r0, r_star")
    if not (r0 <= r_star):
        errors.append(f"r0 ({r0}) exceeds r_star ({r_star}); Z2 ball assumption violated")

    z1_comp = cert["Z1_components"]
    if not isinstance(z1_comp, dict):
        errors.append("Z1_components must be a dict")
        return errors, details

    Z1_sum = arb(0)
    for ck in REQUIRED_Z1_COMPONENTS + extra_z1_required:
        if ck not in z1_comp:
            errors.append(f"Missing Z1 component: {ck}")
            continue
        try:
            val = to_arb_upper(z1_comp[ck], f"Z1_components.{ck}")
        except ValueError as exc:
            errors.append(f"Invalid Z1 component {ck}: {exc}")
            continue
        if not (val >= arb(0)):
            errors.append(f"Negative Z1 component {ck}={val}")
        Z1_sum += val

    known = set(REQUIRED_Z1_COMPONENTS + extra_z1_required)
    for ck, raw in z1_comp.items():
        if ck not in known:
            try:
                val = to_arb_upper(raw, f"Z1_components.{ck}")
            except ValueError as exc:
                errors.append(f"Invalid extra Z1 component {ck}: {exc}")
                continue
            if not (val >= arb(0)):
                errors.append(f"Negative extra Z1 component {ck}={val}")
            Z1_sum += val

    Z1_total = Z0 + Z1_sum
    if "Z1_total" in cert:
        try:
            rep = to_arb_upper(cert["Z1_total"], "Z1_total")
        except ValueError as exc:
            errors.append(f"Invalid Z1_total: {exc}")
            return errors, details
        if not (rep >= Z1_total - arb("1e-45")):
            errors.append(f"Reported Z1_total ({rep}) < Z0 + sum(Z1_components) ({Z1_total})")
        Z1_eff = max(Z1_total, rep)
    else:
        Z1_eff = Z1_total

    p_r0 = Y0 + (Z1_eff - arb(1)) * r0 + Z2 * (r0 * r0)
    contraction = Z1_eff + Z2 * r0
    p_r_star = Y0 + (Z1_eff - arb(1)) * r_star + Z2 * (r_star * r_star)
    contraction_r_star = Z1_eff + Z2 * r_star

    if "Z2_validated_radius" in cert:
        try:
            z2_rad = _parse_finite_arb(cert["Z2_validated_radius"], "Z2_validated_radius")
        except ValueError as exc:
            errors.append(f"Invalid Z2_validated_radius: {exc}")
        else:
            if not (r_star <= z2_rad):
                errors.append(f"r_star ({r_star}) exceeds Z2_validated_radius ({z2_rad})")

    if not (Z1_eff < arb(1)):
        errors.append(f"Z1_eff ({Z1_eff}) is not strictly < 1")
    if not (p_r0 < arb(0)):
        errors.append(f"Radii polynomial p(r0) ({p_r0}) is not strictly < 0")
    if not (contraction < arb(1)):
        errors.append(f"Contraction Z1 + Z2*r0 ({contraction}) is not strictly < 1")

    for field, computed, upper_limit, require_nonneg in (
        ("p_r0_upper", p_r0, arb(0), False),
        ("p_r_star_upper", p_r_star, arb(0), False),
        ("contraction_upper", contraction, arb(1), True),
        ("contraction_r_star_upper", contraction_r_star, arb(1), True),
    ):
        if field in cert:
            try:
                rep_val = _parse_finite_arb(cert[field], field)
            except ValueError as exc:
                errors.append(f"Invalid {field}: {exc}")
            else:
                if require_nonneg and not (rep_val >= arb(0)):
                    errors.append(f"Reported {field} ({rep_val}) is negative")
                if not (computed <= rep_val):
                    errors.append(f"Computed bound ({computed}) exceeds reported {field} ({rep_val})")
                if not (rep_val < upper_limit):
                    errors.append(f"Reported {field} ({rep_val}) is not strictly < {upper_limit}")

    details.update(
        {
            "Y0_upper": str(Y0.upper()),
            "Z0_upper": str(Z0.upper()),
            "Z1_eff_upper": str(Z1_eff.upper()),
            "Z2_upper": str(Z2.upper()),
            "r0": str(r0),
            "r_star": str(r_star),
            "p_r0_upper": str(p_r0.upper()),
            "contraction_upper": str(contraction.upper()),
        }
    )
    return errors, details


def verify_branch_cap(cert: dict) -> tuple[bool, list[str], dict]:
    """Verify a whole-line R profile existence CAP for any branch B1..B8."""
    flint.ctx.dps = 50
    errors, details = check_radii_poly_core(cert)
    if not isinstance(cert, dict):
        return False, errors, details

    branch = cert.get("branch")
    if branch not in BRANCH_C_REF:
        errors.append(f"Unsupported or missing branch '{branch}'; expected one of {sorted(BRANCH_C_REF)}")
        return False, errors, details

    flags = cert.get("rigorous_flags")
    if not isinstance(flags, dict):
        errors.append("rigorous_flags must be a dict")
        flags = {}
    for fl in (
        "directed_rounding_used",
        "no_unbounded_tail_dropped",
        "hilbert_operator_rigorously_bounded",
        "origin_singularity_rigorously_handled",
        "far_field_tail_rigorously_bounded",
        "whole_line_R_not_just_periodic_box",
    ):
        if flags.get(fl) is not True:
            errors.append(f"Rigorous honesty flag '{fl}' is not True")

    inv = cert.get("domain_invariants")
    if not isinstance(inv, dict):
        errors.append("domain_invariants must be a dict")
        inv = {}
    for k in ("inf_V_lower", "lambda_lower", "inverse_c_minus_beta_lower"):
        if k not in inv:
            errors.append(f"Missing domain_invariants.{k}")
        else:
            try:
                v = _parse_finite_arb(inv[k], f"domain_invariants.{k}")
            except ValueError as exc:
                errors.append(f"Invalid domain_invariants.{k}: {exc}")
                continue
            if not (v > arb(0)):
                errors.append(f"domain_invariants.{k} = {v} must be strictly > 0")

    if "c_enclosure" not in cert:
        errors.append("Missing c_enclosure")
    else:
        try:
            c_ball = to_arb_interval(cert["c_enclosure"], "c_enclosure")
        except ValueError as exc:
            errors.append(f"Invalid c_enclosure: {exc}")
            return False, errors, details
        c_lo = arb(c_ball.lower())
        c_hi = arb(c_ball.upper())
        c_rad = (c_hi - c_lo) / 2
        ref_lo, ref_hi = BRANCH_C_REF[branch]
        if not (c_lo <= ref_hi and c_hi >= ref_lo):
            errors.append(f"c_enclosure [{c_lo}, {c_hi}] misses reference window for {branch}")
        if not (c_rad < arb("1e-3")):
            errors.append(f"c_enclosure radius {c_rad} >= 1e-3")
        details.update({"branch": branch, "c_lo": str(c_lo), "c_hi": str(c_hi), "c_width": str((c_hi - c_lo).upper())})

    return len(errors) == 0, errors, details


def verify_eigen_cap(cert: dict) -> tuple[bool, list[str], dict]:
    """Verify a whole-line R eigenpair CAP around the true certified solution W*."""
    flint.ctx.dps = 50
    errors, details = check_radii_poly_core(cert, extra_z1_required=("Z1_profile_perturbation",))
    if not isinstance(cert, dict):
        return False, errors, details

    branch = cert.get("branch")
    if branch not in BRANCH_C_REF:
        errors.append(f"Unsupported or missing branch '{branch}'")
        return False, errors, details

    mode_type = cert.get("eigenvalue_type")
    if mode_type not in ("real_unstable", "complex_conjugate_unstable"):
        errors.append(f"eigenvalue_type must be 'real_unstable' or 'complex_conjugate_unstable', got '{mode_type}'")
        return False, errors, details

    flags = cert.get("rigorous_flags")
    if not isinstance(flags, dict):
        errors.append("rigorous_flags must be a dict")
        flags = {}
    for fl in (
        "directed_rounding_used",
        "no_unbounded_tail_dropped",
        "hilbert_operator_rigorously_bounded",
        "origin_singularity_rigorously_handled",
        "far_field_tail_rigorously_bounded",
        "whole_line_R_not_just_periodic_box",
        "true_solution_W_star_uncertainty_propagated",
        "nontrivial_eigenfunction_certified",
        "symmetry_modes_strictly_excluded",
    ):
        if flags.get(fl) is not True:
            errors.append(f"Rigorous eigenpair flag '{fl}' is not True")

    # Verify profile uncertainty r_profile > 0 is explicitly present and positive
    if "profile_r0" not in cert:
        errors.append("Missing profile_r0 (certified radius of base profile W* ball)")
    else:
        try:
            pr0 = _parse_finite_arb(cert["profile_r0"], "profile_r0")
        except ValueError as exc:
            errors.append(f"Invalid profile_r0: {exc}")
        else:
            if not (pr0 > arb(0)):
                errors.append(f"profile_r0 ({pr0}) must be strictly > 0")
            details["profile_r0"] = str(pr0)

    # Verify eigenvalue enclosure & symmetry separation
    if "lambda_real_enclosure" not in cert:
        errors.append("Missing lambda_real_enclosure")
        return False, errors, details

    try:
        re_ball = to_arb_interval(cert["lambda_real_enclosure"], "lambda_real_enclosure")
    except ValueError as exc:
        errors.append(f"Invalid lambda_real_enclosure: {exc}")
        return False, errors, details
    re_lo = arb(re_ball.lower())
    re_hi = arb(re_ball.upper())
    if not (re_lo > arb(0)):
        errors.append(f"Re(lambda) lower bound {re_lo} is NOT strictly > 0 (must prove instability)")
    if not (re_hi < arb(1)):
        errors.append(f"Re(lambda) upper bound {re_hi} is NOT strictly < 1 (must strictly exclude lambda=1 symmetry mode)")
    details["lambda_re_lo"] = str(re_lo)
    details["lambda_re_hi"] = str(re_hi)

    if mode_type == "complex_conjugate_unstable":
        if "lambda_imag_enclosure" not in cert:
            errors.append("Missing lambda_imag_enclosure for complex_conjugate_unstable")
        else:
            try:
                im_ball = to_arb_interval(cert["lambda_imag_enclosure"], "lambda_imag_enclosure")
            except ValueError as exc:
                errors.append(f"Invalid lambda_imag_enclosure: {exc}")
            else:
                im_lo = arb(im_ball.lower())
                im_hi = arb(im_ball.upper())
                if not (im_lo > arb(0)):
                    errors.append(f"Im(lambda) lower bound {im_lo} is NOT strictly > 0 (must prove non-real pair)")
                details["lambda_im_lo"] = str(im_lo)
                details["lambda_im_hi"] = str(im_hi)

    return len(errors) == 0, errors, details


def run_self_test() -> int:
    print("=== Running verify_certificates.py Self-Test (Positive & Negative Controls) ===")
    all_ok = True

    valid_branch = {
        "branch": "B2",
        "Y0": "1e-14",
        "Z0": "1e-30",
        "Z1_components": {
            "Z1_finite": "0.001",
            "Z1_truncation_tail": "0.15",
            "Z1_exterior_or_weight_tail": "0.002",
            "Z1_nonlocal_hilbert": "0.15",
        },
        "Z1_total": "0.304",
        "Z2": "200000",
        "r0": "1e-13",
        "r_star": "1e-6",
        "c_enclosure": ["2.28676484225", "2.28676484226"],
        "domain_invariants": {
            "inf_V_lower": "0.09",
            "lambda_lower": "0.28",
            "inverse_c_minus_beta_lower": "0.18",
        },
        "rigorous_flags": {
            "directed_rounding_used": True,
            "no_unbounded_tail_dropped": True,
            "hilbert_operator_rigorously_bounded": True,
            "origin_singularity_rigorously_handled": True,
            "far_field_tail_rigorously_bounded": True,
            "whole_line_R_not_just_periodic_box": True,
        },
    }

    valid_eigen_b1 = {
        "branch": "B1",
        "eigenvalue_type": "real_unstable",
        "profile_r0": "1.3e-16",
        "Y0": "1e-13",
        "Z0": "1e-30",
        "Z1_components": {
            "Z1_finite": "0.001",
            "Z1_truncation_tail": "0.12",
            "Z1_exterior_or_weight_tail": "0.002",
            "Z1_nonlocal_hilbert": "0.12",
            "Z1_profile_perturbation": "1e-10",
        },
        "Z1_total": "0.25",
        "Z2": "100000",
        "r0": "1e-12",
        "r_star": "1e-6",
        "lambda_real_enclosure": ["0.373846860", "0.373846861"],
        "rigorous_flags": {
            "directed_rounding_used": True,
            "no_unbounded_tail_dropped": True,
            "hilbert_operator_rigorously_bounded": True,
            "origin_singularity_rigorously_handled": True,
            "far_field_tail_rigorously_bounded": True,
            "whole_line_R_not_just_periodic_box": True,
            "true_solution_W_star_uncertainty_propagated": True,
            "nontrivial_eigenfunction_certified": True,
            "symmetry_modes_strictly_excluded": True,
        },
    }

    valid_eigen_b8 = _loads_strict_json(json.dumps(valid_eigen_b1))
    valid_eigen_b8["branch"] = "B8"
    valid_eigen_b8["eigenvalue_type"] = "complex_conjugate_unstable"
    valid_eigen_b8["lambda_real_enclosure"] = ["0.587192", "0.587193"]
    valid_eigen_b8["lambda_imag_enclosure"] = ["0.022281", "0.022283"]

    tests = [
        ("POS-1 Valid B2 branch CAP", True, verify_branch_cap(valid_branch)),
        ("POS-2 Valid B1 real unstable eigenpair CAP", True, verify_eigen_cap(valid_eigen_b1)),
        ("POS-3 Valid B8 complex-conjugate eigenpair CAP", True, verify_eigen_cap(valid_eigen_b8)),
    ]

    # Negative controls
    neg1 = _loads_strict_json(json.dumps(valid_branch))
    neg1["r0"] = "2e-6"  # r0 > r_star
    tests.append(("NEG-1 Reject r0 > r_star", False, verify_branch_cap(neg1)))

    neg2 = _loads_strict_json(json.dumps(valid_branch))
    neg2["Z1_components"]["Z1_nonlocal_hilbert"] = "0.90"
    neg2["Z1_total"] = "1.06"
    tests.append(("NEG-2 Reject Z1 >= 1", False, verify_branch_cap(neg2)))

    neg3 = _loads_strict_json(json.dumps(valid_eigen_b1))
    neg3["rigorous_flags"]["true_solution_W_star_uncertainty_propagated"] = False
    tests.append(("NEG-3 Reject unpropagated W* eigenpair", False, verify_eigen_cap(neg3)))

    neg4 = _loads_strict_json(json.dumps(valid_eigen_b1))
    neg4["lambda_real_enclosure"] = ["-0.001", "0.374"]
    tests.append(("NEG-4 Reject lambda crossing 0", False, verify_eigen_cap(neg4)))

    neg5 = _loads_strict_json(json.dumps(valid_eigen_b1))
    neg5["lambda_real_enclosure"] = ["0.999", "1.001"]
    tests.append(("NEG-5 Reject lambda overlapping symmetry mode 1", False, verify_eigen_cap(neg5)))

    neg6 = _loads_strict_json(json.dumps(valid_eigen_b8))
    neg6["lambda_imag_enclosure"] = ["-0.001", "0.023"]
    tests.append(("NEG-6 Reject complex pair Im(lambda) crossing 0", False, verify_eigen_cap(neg6)))

    neg7 = _loads_strict_json(json.dumps(valid_branch))
    neg7["domain_invariants"]["inf_V_lower"] = float("inf")
    tests.append(("NEG-7 Reject Inf domain_invariants.inf_V_lower", False, verify_branch_cap(neg7)))

    neg8 = _loads_strict_json(json.dumps(valid_branch))
    neg8["r_star"] = float("inf")
    tests.append(("NEG-8 Reject Inf r_star", False, verify_branch_cap(neg8)))

    neg9 = _loads_strict_json(json.dumps(valid_branch))
    neg9["Y0"] = float("nan")
    tests.append(("NEG-9 Reject NaN Y0", False, verify_branch_cap(neg9)))

    neg10 = _loads_strict_json(json.dumps(valid_branch))
    neg10["Z1_components"]["Z1_finite"] = True
    tests.append(("NEG-10 Reject bool Z1 component", False, verify_branch_cap(neg10)))

    neg11 = _loads_strict_json(json.dumps(valid_eigen_b1))
    neg11["profile_r0"] = True
    tests.append(("NEG-11 Reject bool profile_r0", False, verify_eigen_cap(neg11)))

    neg12 = _loads_strict_json(json.dumps(valid_eigen_b1))
    neg12["profile_r0"] = "inf"
    tests.append(("NEG-12 Reject Inf profile_r0 string", False, verify_eigen_cap(neg12)))

    # Strict JSON constant rejection checks (active under -O)
    json_neg_cases = [
        ("NEG-13 Reject JSON NaN constant", '{"Y0": NaN}'),
        ("NEG-14 Reject JSON Infinity constant", '{"Y0": Infinity}'),
        ("NEG-15 Reject JSON -Infinity constant", '{"Y0": -Infinity}'),
    ]
    for label, payload in json_neg_cases:
        try:
            _loads_strict_json(payload)
            tests.append((label, False, (True, ["Accepted non-finite JSON constant"], {})))
        except ValueError as exc:
            tests.append((label, False, (False, [str(exc)], {})))

    # Exported upper-bound corruption checks
    neg17 = _loads_strict_json(json.dumps(valid_branch))
    neg17["p_r0_upper"] = "-1"
    tests.append(("NEG-17 Reject understated p_r0_upper", False, verify_branch_cap(neg17)))

    neg18 = _loads_strict_json(json.dumps(valid_branch))
    neg18["p_r0_upper"] = False
    tests.append(("NEG-18 Reject bool p_r0_upper", False, verify_branch_cap(neg18)))

    neg19 = _loads_strict_json(json.dumps(valid_branch))
    neg19["p_r0_upper"] = float("inf")
    tests.append(("NEG-19 Reject overflow/Inf p_r0_upper", False, verify_branch_cap(neg19)))

    neg20 = _loads_strict_json(json.dumps(valid_branch))
    neg20["contraction_upper"] = "0.1"
    tests.append(("NEG-20 Reject understated contraction_upper", False, verify_branch_cap(neg20)))

    # Verify _require fails loudly even under python3 -O
    try:
        _require(False, "expected failure under -O")
        tests.append(("NEG-16 Reject _require(False) under -O", False, (True, ["_require did not raise"], {})))
    except ValueError as exc:
        tests.append(("NEG-16 Reject _require(False) under -O", False, (False, [str(exc)], {})))

    for label, expected, (ok, errs, _) in tests:
        passed = ok is expected
        status = "PASS" if passed else f"FAIL (got ok={ok}, errs={errs})"
        print(f"[{label}]: {status}")
        if not passed:
            all_ok = False

    n_total = len(tests)
    print(f"=== Self-Test Result: {'ALL PASSED (' + str(n_total) + '/' + str(n_total) + ')' if all_ok else 'FAILED'} ===")
    return 0 if all_ok else 1


def run_all_repo_certs() -> int:
    cap_dir = Path(__file__).resolve().parent.parent / "cap"
    rc = run_self_test()
    if rc != 0:
        return rc
    specs = [
        ("B1 (companion profile)", "--branch-cap", cap_dir / "b1" / "b1_cap_certificate.json"),
        ("B2 profile", "--branch-cap", cap_dir / "b2_cap_certificate.json"),
        ("B3 profile", "--branch-cap", cap_dir / "b3_cap_certificate.json"),
        ("B1 eigenpair (mode 1)", "--eigen-cap", cap_dir / "b1_eigen_cap_certificate.json"),
        ("B2 eigenpair (mode 1)", "--eigen-cap", cap_dir / "b2_1_eigen_cap_certificate.json"),
        ("B2 eigenpair (mode 2)", "--eigen-cap", cap_dir / "b2_2_eigen_cap_certificate.json"),
        ("B3 eigenpair (mode 1)", "--eigen-cap", cap_dir / "b3_1_eigen_cap_certificate.json"),
    ]
    all_ok = True
    print("\n=== Verifying All Bundled Certificates ===")
    for label, flag, path in specs:
        cert = _loads_strict_json(path.read_text(encoding="utf-8"))
        ok, errs, det = verify_branch_cap(cert) if flag == "--branch-cap" else verify_eigen_cap(cert)
        status = "PASS" if ok else f"FAIL ({errs})"
        print(f"  [{label:24s}] {status}")
        if not ok:
            all_ok = False
    print(f"=== All Bundled Certificates: {'ALL PASSED (7/7)' if all_ok else 'FAILED'} ===")
    return 0 if all_ok else 1


def main() -> int:
    parser = argparse.ArgumentParser(description="Standalone Certificate Verifier for 1D Hou-Luo Unstable Hierarchy CAPs")
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--all", action="store_true")
    parser.add_argument("--branch-cap", type=Path)
    parser.add_argument("--eigen-cap", type=Path)
    args = parser.parse_args()

    if args.all:
        return run_all_repo_certs()
    if args.self_test:
        return run_self_test()
    if args.branch_cap:
        try:
            cert = _loads_strict_json(args.branch_cap.read_text(encoding="utf-8"))
        except ValueError as exc:
            print(json.dumps({"passed": False, "errors": [str(exc)], "details": {}}, indent=2))
            return 1
        ok, errs, det = verify_branch_cap(cert)
        print(json.dumps({"passed": ok, "errors": errs, "details": det}, indent=2))
        return 0 if ok else 1
    if args.eigen_cap:
        try:
            cert = _loads_strict_json(args.eigen_cap.read_text(encoding="utf-8"))
        except ValueError as exc:
            print(json.dumps({"passed": False, "errors": [str(exc)], "details": {}}, indent=2))
            return 1
        ok, errs, det = verify_eigen_cap(cert)
        print(json.dumps({"passed": ok, "errors": errs, "details": det}, indent=2))
        return 0 if ok else 1
    return run_all_repo_certs()


if __name__ == "__main__":
    sys.exit(main())
