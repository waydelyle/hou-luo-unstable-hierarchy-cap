#!/usr/bin/env python3
"""Generate publication-grade 3-panel diagnostic figure for the 1D Hou-Luo
unstable self-similar blow-up hierarchy CAPs.

Reads the 7 certified JSON files directly from cap/ and writes
figures/diagnostic.png (<= 150 KB).
"""

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image


REPO_ROOT = Path(__file__).resolve().parent.parent
CAP_DIR = REPO_ROOT / "cap"
OUT_PNG = Path(__file__).resolve().parent / "diagnostic.png"


def mid_and_width(pair):
    lo_d, hi_d = Decimal(pair[0]), Decimal(pair[1])
    mid = float((lo_d + hi_d) / Decimal(2))
    return mid, hi_d - lo_d


def sci_up(value, digits: int) -> str:
    # Upward-rounded scientific display, so a printed upper bound stays valid
    d = Decimal(value)
    d = d.quantize(Decimal(1).scaleb(d.adjusted() - digits), rounding=ROUND_CEILING)
    mantissa, exponent = f"{d:.{digits}e}".split("e")
    return f"{mantissa}e{int(exponent)}"


def fixed_down(value, digits: int) -> str:
    # Downward-rounded fixed-point display, so a printed lower bound stays valid
    return str(Decimal(value).quantize(Decimal(1).scaleb(-digits), rounding=ROUND_FLOOR))


def ceil_6(s: str) -> str:
    # Outward-rounded 6-decimal display for Z0+Z1 upper bounds
    val = Decimal(s)
    scaled = (val * Decimal("1000000"))
    n = int(scaled)
    if Decimal(n) < scaled:
        n += 1
    return f"{n / 1_000_000:.6f}"


def main() -> None:
    c_b1 = json.loads((CAP_DIR / "b1" / "b1_cap_certificate.json").read_text())
    c_b2 = json.loads((CAP_DIR / "b2_cap_certificate.json").read_text())
    c_b3 = json.loads((CAP_DIR / "b3_cap_certificate.json").read_text())
    e_b1 = json.loads((CAP_DIR / "b1_eigen_cap_certificate.json").read_text())
    e_b21 = json.loads((CAP_DIR / "b2_1_eigen_cap_certificate.json").read_text())
    e_b22 = json.loads((CAP_DIR / "b2_2_eigen_cap_certificate.json").read_text())
    e_b31 = json.loads((CAP_DIR / "b3_1_eigen_cap_certificate.json").read_text())

    NAVY = "#1B365D"
    TEAL = "#0F766E"
    BLUE = "#2563EB"
    AMBER = "#B45309"
    CRIMSON = "#DC2626"
    PURPLE = "#7C3AED"
    SLATE = "#475569"
    LIGHT_BG = "#F8FAFC"
    GRID_COL = "#CBD5E1"

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.3,
        "axes.titlesize": 10.3,
        "axes.labelsize": 9.2,
        "xtick.labelsize": 8.6,
        "ytick.labelsize": 8.6,
        "axes.edgecolor": "#94A3B8",
        "axes.linewidth": 0.9,
    })

    fig = plt.figure(figsize=(14.4, 8.1), dpi=160, facecolor="white")
    gs = fig.add_gridspec(
        2, 2,
        height_ratios=[1.22, 0.92],
        width_ratios=[0.95, 1.28],
        hspace=0.33,
        wspace=0.20,
        left=0.058, right=0.978, top=0.845, bottom=0.068,
    )

    fig.suptitle(
        "1D Hou-Luo Unstable Self-Similar Blow-Up Hierarchy: Six Whole-Line R flint.arb Computer-Assisted Proofs",
        fontsize=13.2, fontweight="bold", color=NAVY, y=0.962,
    )
    fig.text(
        0.5, 0.916,
        "Rigorous profile existence (B2, B3; B1 companion CAP), algebraic simplicity, symmetry exclusion, and Morse index lower bounds (ind(B2) >= 2)",
        ha="center", va="center", fontsize=9.3, color=SLATE,
    )

    # =========================================================================
    # PANEL A: Scaling Exponent Hierarchy c_j (Ground state B0 vs Certified B1, B2, B3)
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.set_facecolor(LIGHT_BG)

    c0_mid = 2.99870
    c1_mid, c1_w = mid_and_width(c_b1["c_enclosure"])
    c2_mid, c2_w = mid_and_width(c_b2["c_enclosure"])
    c3_mid, c3_w = mid_and_width(c_b3["c_enclosure"])

    xs = np.array([0, 1, 2, 3])
    ys = np.array([c0_mid, c1_mid, c2_mid, c3_mid])

    ax_a.axhline(2.0, color="#64748B", linestyle="--", linewidth=1.0, zorder=1)
    ax_a.text(-0.28, 2.022, "c = 2 (conjectural limit)", fontsize=8.0, color="#64748B", ha="left")

    ax_a.plot(xs, ys, color="#94A3B8", linewidth=1.6, zorder=2)

    ax_a.scatter([0], [c0_mid], s=85, marker="D", facecolor="#FFFFFF",
                 edgecolor=SLATE, linewidth=1.8, zorder=4,
                 label="B0 ground state (Chen-Hou-Huang CAP)")
    ax_a.scatter([1], [c1_mid], s=95, marker="o", color=BLUE, edgecolor="white",
                 linewidth=1.1, zorder=5, label="B1 certified (companion CAP)")
    ax_a.scatter([2, 3], [c2_mid, c3_mid], s=105, marker="s", color=TEAL, edgecolor="white",
                 linewidth=1.1, zorder=5, label="B2, B3 certified (this work)")

    annots = [
        (0, c0_mid, "B0: c0 = 2.99870 +/- 6e-5", (10, -16), SLATE, "left"),
        (1, c1_mid, f"B1: c1 ~ {c1_mid:.10f}\n(width <= {sci_up(c1_w, 2)})", (12, 10), BLUE, "left"),
        (2, c2_mid, f"B2: c2 ~ {c2_mid:.10f}\n(width <= {sci_up(c2_w, 2)})", (-12, -40), TEAL, "center"),
        (3, c3_mid, f"B3: c3 ~ {c3_mid:.9f}\n(width <= {sci_up(c3_w, 2)})", (14, 24), TEAL, "right"),
    ]
    for x, y, txt, offset, col, ha in annots:
        ax_a.annotate(
            txt, xy=(x, y), xytext=offset, textcoords="offset points",
            fontsize=8.0, fontweight="bold" if x >= 1 else "normal",
            color=col, ha=ha,
            bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor=col, alpha=0.94, lw=0.75),
            arrowprops=dict(arrowstyle="-", color=col, lw=0.75, shrinkA=2, shrinkB=4),
            zorder=6,
        )

    ax_a.set_xlim(-0.35, 3.35)
    ax_a.set_ylim(1.94, 3.13)
    ax_a.set_xticks([0, 1, 2, 3])
    ax_a.set_xticklabels(["B0\n(ground)", "B1\n(1st)", "B2\n(2nd)", "B3\n(3rd)"])
    ax_a.set_ylabel("Self-similar scaling exponent c")
    ax_a.set_title("A. Certified Scaling Exponent Hierarchy (B0 to B3)", fontweight="bold", color=NAVY, pad=9)
    ax_a.grid(True, axis="y", linestyle=":", color=GRID_COL, alpha=0.85)
    ax_a.legend(loc="upper right", fontsize=7.6, frameon=True, facecolor="white", edgecolor=GRID_COL)

    # =========================================================================
    # PANEL B: Certified Unstable Spectrum vs All Five Symmetry Modes
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.set_facecolor(LIGHT_BG)

    ax_b.axvspan(0.0, 1.0, color="#EFF6FF", alpha=0.85, zorder=0)
    ax_b.axvline(0.0, color=CRIMSON, linestyle="--", linewidth=1.2, zorder=2)
    ax_b.axvline(1.0, color=CRIMSON, linestyle="--", linewidth=1.2, zorder=2)

    rows = [
        ("B1\n(ind >= 1)", 2.0, c1_mid, [
            (e_b1, "lam1(B1)", BLUE, 0.30, 0.373847),
        ]),
        ("B2\n(ind >= 2)", 1.0, c2_mid, [
            (e_b21, "lam1(B2)", TEAL, 0.30, 0.635),
            (e_b22, "lam2(B2)", AMBER, 0.30, 0.215),
        ]),
        ("B3\n(ind >= 1)", 0.0, c3_mid, [
            (e_b31, "lam1(B3)", PURPLE, 0.30, 0.662131),
        ]),
    ]

    for label, y0, c_val, modes in rows:
        ax_b.axhline(y0, color="#CBD5E1", linewidth=1.0, zorder=1)
        sym_vals = [0.0, c_val / 2.0 - 1.0, c_val - 2.0, 1.0]
        ax_b.scatter(sym_vals, [y0] * 4, marker="x", s=58, color=CRIMSON, linewidths=1.8, zorder=4)

        for cert_e, mname, col, dy, x_txt in modes:
            l_mid, _ = mid_and_width(cert_e["lambda_real_enclosure"])
            min_gap = min(Decimal(v) for v in cert_e["symmetry_gap_lower"].values())
            ax_b.scatter([l_mid], [y0], s=110, marker="o", color=col, edgecolor="white", linewidth=1.2, zorder=6)
            ax_b.annotate(
                f"{mname} ~ {l_mid:.6f}\nmin sym gap >= {fixed_down(min_gap, 4)}",
                xy=(l_mid, y0), xytext=(x_txt, y0 + dy),
                fontsize=7.7, fontweight="bold", color=col, ha="center", va="center",
                bbox=dict(boxstyle="round,pad=0.20", facecolor="white", edgecolor=col, lw=0.8, alpha=0.96),
                arrowprops=dict(arrowstyle="-", color=col, lw=0.8, shrinkB=5),
                zorder=7,
            )

    # Certified disjoint gap between lam1(B2) and lam2(B2), placed cleanly BELOW B2 line
    l21_lo_d = Decimal(e_b21["lambda_real_enclosure"][0])
    l22_hi_d = Decimal(e_b22["lambda_real_enclosure"][1])
    l21_lo, l22_hi = float(l21_lo_d), float(l22_hi_d)
    ax_b.annotate(
        "", xy=(l21_lo, 0.78), xytext=(l22_hi, 0.78),
        arrowprops=dict(arrowstyle="<->", color=NAVY, lw=1.25),
        zorder=6,
    )
    ax_b.text(
        0.5 * (l21_lo + l22_hi), 0.61,
        f"Disjoint gap >= {fixed_down(l21_lo_d - l22_hi_d, 6)}",
        fontsize=7.8, fontweight="bold", color=NAVY, ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.18", facecolor="#FEF3C7", edgecolor="#D97706", lw=0.75),
        zorder=7,
    )

    # Symmetry mode labels cleanly inside top area (no clipping!)
    edge_box = dict(boxstyle="round,pad=0.15", facecolor=LIGHT_BG, edgecolor="none")
    ax_b.text(0.0, 2.75, "0\n(dilation)", fontsize=7.3, color=CRIMSON, ha="center", va="top", bbox=edge_box, zorder=5)
    ax_b.text(1.0, 2.75, "1\n(time shift)", fontsize=7.3, color=CRIMSON, ha="center", va="top", bbox=edge_box, zorder=5)
    ax_b.text(c1_mid / 2.0 - 1.0, 2.72, "c/2 - 1", fontsize=7.3, color=CRIMSON, ha="center", va="top")
    ax_b.text(c1_mid - 2.0 + 0.04, 2.72, "c - 2", fontsize=7.3, color=CRIMSON, ha="center", va="top")

    ax_b.set_xlim(-0.08, 1.09)
    ax_b.set_ylim(-0.62, 2.84)
    ax_b.set_yticks([0.0, 1.0, 2.0])
    ax_b.set_yticklabels(["B3\n(ind >= 1)", "B2\n(ind >= 2)", "B1\n(ind >= 1)"], fontweight="bold")
    ax_b.set_xlabel("Real eigenvalue parameter lambda (symmetry mode c > 2.21 lies to the right)")
    ax_b.set_title("B. Certified Simple Unstable Eigenvalues vs Symmetry Modes {0, c/2-1, c-2, 1, c}", fontweight="bold", color=NAVY, pad=9)
    ax_b.grid(True, axis="x", linestyle=":", color=GRID_COL, alpha=0.85)

    leg_handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=NAVY, markersize=7.5, label="Certified simple eigenvalue (flint.arb)"),
        plt.Line2D([0], [0], marker="x", color=CRIMSON, linestyle="None", markersize=7.0, markeredgewidth=1.8, label="Excluded symmetry mode"),
    ]
    ax_b.legend(handles=leg_handles, loc="lower left", bbox_to_anchor=(0.10, 0.0), ncol=2, fontsize=7.5, frameon=True, facecolor="white", edgecolor=GRID_COL)

    # =========================================================================
    # PANEL C: Verification Summary Card for All 6 Whole-Line R Certificates
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, :])
    ax_c.axis("off")
    ax_c.set_title(
        "C. Rigorous Radii-Polynomial Verification Card (All 6 Whole-Line R Certificates)",
        fontweight="bold", color=NAVY, loc="left", pad=5, fontsize=10.3,
    )

    headers = [
        "Theorem / Target",
        "Norm",
        "N",
        "Z0 + Z1 (< 1)",
        "r0 (approx.)",
        "p(r0) <",
        "r*",
        "p(r*) <",
        "Certified Enclosure / Result",
    ]

    def fmt_sci(s):
        # Upward rounding: radii and polynomial upper bounds stay valid as printed
        return sci_up(s, 3)

    table_rows = [
        [
            "B2 Profile (Thm 2)",
            "X",
            str(c_b2["N"]),
            ceil_6(c_b2["Z1_total"]),
            fmt_sci(c_b2["r0"]),
            fmt_sci(c_b2["p_r0_upper"]),
            "1e-7",
            fmt_sci(c_b2["p_r_star_upper"]),
            "c2 in [2.286764842246, 2.286764842255]  (unique in B(r*))",
        ],
        [
            "B3 Profile (Thm 2)",
            "X_alpha",
            str(c_b3["N"]),
            ceil_6(c_b3["Z1_total"]),
            fmt_sci(c_b3["r0"]),
            fmt_sci(c_b3["p_r0_upper"]),
            "1e-8",
            fmt_sci(c_b3["p_r_star_upper"]),
            "c3 in [2.210916421721, 2.210916422097]  (unique in B(r*))",
        ],
        [
            "B1 Mode 1 (Thm 1)",
            "X",
            str(e_b1["N"]),
            ceil_6(e_b1["Z1_total"]),
            fmt_sci(e_b1["r0"]),
            fmt_sci(e_b1["p_r0_upper"]),
            "1e-7",
            fmt_sci(e_b1["p_r_star_upper"]),
            "lam1 in [0.373846860274, 0.373846860279]  (simple, ind >= 1)",
        ],
        [
            "B2 Mode 1 (Thm 3)",
            "X",
            str(e_b21["N"]),
            ceil_6(e_b21["Z1_total"]),
            fmt_sci(e_b21["r0"]),
            fmt_sci(e_b21["p_r0_upper"]),
            "1e-7",
            fmt_sci(e_b21["p_r_star_upper"]),
            "lam1 in [0.573931882722, 0.573931954973]  (simple)",
        ],
        [
            "B2 Mode 2 (Thm 3)",
            "||.||_mom",
            str(e_b22["N"]),
            ceil_6(e_b22["Z1_total"]),
            fmt_sci(e_b22["r0"]),
            fmt_sci(e_b22["p_r0_upper"]),
            "1e-4",
            fmt_sci(e_b22["p_r_star_upper"]),
            "lam2 in [0.226765605619, 0.226765637767]  (simple, ind >= 2)",
        ],
        [
            "B3 Mode 1 (Thm 4)",
            "X",
            str(e_b31["N"]),
            ceil_6(e_b31["Z1_total"]),
            fmt_sci(e_b31["r0"]),
            fmt_sci(e_b31["p_r0_upper"]),
            "9.999999e-6",
            fmt_sci(e_b31["p_r_star_upper"]),
            "lam1 in [0.662118739234, 0.662143376656]  (simple, ind >= 1)",
        ],
    ]

    col_widths = [0.130, 0.062, 0.042, 0.086, 0.080, 0.086, 0.076, 0.086, 0.352]
    tbl = ax_c.table(
        cellText=table_rows,
        colLabels=headers,
        colWidths=col_widths,
        loc="center",
        cellLoc="center",
        bbox=[0.0, 0.22, 1.0, 0.77],
    )
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(8.1)

    for (r, c), cell in tbl.get_celld().items():
        cell.set_edgecolor("#CBD5E1")
        cell.set_linewidth(0.7)
        if r == 0:
            cell.set_facecolor(NAVY)
            cell.set_text_props(color="white", fontweight="bold")
        else:
            cell.set_facecolor("#F8FAFC" if r % 2 == 1 else "white")
            if c == 0:
                cell.set_text_props(fontweight="bold", color=NAVY, ha="left")
            elif c == 8:
                cell.set_text_props(color="#0F172A", ha="left")
            elif c in (3, 5, 7):
                cell.set_text_props(color=TEAL, fontweight="bold")

    ax_c.text(
        0.5, 0.165,
        "Shortened displays: Z0 + Z1, r0, p(r0), and p(r*) are rounded upward; p is evaluated at the full stored radii. "
        "B3 mode 1: r* shown conservatively (stored r* < 1e-5; Z2 validated on radius 1e-5).",
        fontsize=7.8, color=SLATE, ha="center", va="center",
    )
    ax_c.text(
        0.5, 0.075,
        "Complementary checks: verify_certificates.py (7/7 certificates, 9/9 self-tests); cleanroom_verify.py (6/6 cases; 8 negative controls "
        "on a fresh checkout, 9 after matrix regeneration);\nindependent_ode_eigen_check.py (sampled residual diagnostics, 5 negative controls); "
        "symbolic_check.py (selected identities, 0 remainder); checks.py (58 rejections plus an optional digest check).",
        fontsize=7.8, color=SLATE, ha="center", va="center", linespacing=1.35,
    )
    ax_c.text(
        0.5, -0.02,
        "Strict scope (Section 13): lower bounds on Morse index only (not exact); linear instability only (not nonlinear); "
        "local uniqueness in certified balls only; no claims on B4 to B8 or uncertified B3 eigenvalues.",
        fontsize=7.8, color="#64748B", style="italic", ha="center", va="center",
    )

    tmp_png = OUT_PNG.with_suffix(".tmp.png")
    fig.savefig(tmp_png, dpi=160, facecolor="white")
    plt.close(fig)

    img = Image.open(tmp_png).convert("RGBA")
    bg = Image.new("RGB", img.size, (255, 255, 255))
    bg.paste(img, mask=img.split()[3])
    q = bg.quantize(colors=128, method=Image.Quantize.FASTOCTREE, dither=Image.Dither.NONE)
    q.save(OUT_PNG, format="PNG", optimize=True)
    tmp_png.unlink(missing_ok=True)
    size_bytes = OUT_PNG.stat().st_size
    print(f"Wrote {OUT_PNG} ({size_bytes:,} bytes = {size_bytes / 1024:.1f} KB)")
    assert size_bytes <= 150 * 1024, f"PNG exceeds 150 KB: {size_bytes} bytes"


if __name__ == "__main__":
    main()
