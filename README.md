# Six Whole-Line Computer-Assisted Proofs for the 1D Hou-Luo Unstable Self-Similar Blow-Up Hierarchy (`B1`, `B2`, `B3`, and Morse Index `>= 2`)

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

This repository contains six self-contained, whole-line `R` computer-assisted proofs (CAPs) in `python-flint` (`flint.arb` rigorous ball arithmetic) for the unstable self-similar blow-up hierarchy of the one-dimensional Hou-Luo model on the entire real line `R`:

```text
omega_t + u omega_x = theta_x,    theta_t + u theta_x = 0,    u_x = H(omega),    u(0, t) = 0,
H(f)(x) = (1/pi) PV int_R f(y) / (x - y) dy.
```

Together with the companion `B1` existence proof, these certificates rigorously establish:

1. **Theorem 1 (`B1` linear instability & algebraic simplicity):** `lambda_1(B1) in [0.373846860274966, 0.373846860278541]`, algebraically simple, strictly separated from all five symmetry modes by `>= 0.0738`, proving `ind(B1) >= 1`.
2. **Theorem 2 (`B2` and `B3` smooth whole-line profiles):** Existence, `C^inf(R)` smoothness, global positivity (`W > 0` on `X > 0`), and local uniqueness of the unstable self-similar blow-up profiles `B2` (`c_2 in [2.286764842246528, 2.286764842254920]`) and `B3` (`c_3 in [2.210916421721171, 2.210916422096460]`), strictly distinct from each other and from `B1` (`c_1 in [2.447674694067242, 2.447674694067244]`).
3. **Theorem 3 (`B2` double linear instability, Morse index `>= 2`):** Two algebraically simple real unstable eigenvalues on the exact same certified profile `W_2^*`,
   - `lambda_1(B2) in [0.573931882722404, 0.573931954972756]`
   - `lambda_2(B2) in [0.226765605619888, 0.226765637766138]`
   strictly separated from each other by `lambda_1 - lambda_2 >= 0.347166` and from all five symmetry modes by `>= 0.0599`, proving `ind(B2) >= 2`.
4. **Theorem 4 (`B3` linear instability & algebraic simplicity):** `lambda_1(B3) in [0.662118739234480, 0.662143376655012]`, algebraically simple, strictly separated from all five symmetry modes by `>= 0.337856`, proving `ind(B3) >= 1`.

![Six Whole-Line 1D Hou-Luo Unstable Hierarchy CAP Diagnostic](figures/diagnostic.png)

## Companion Repositories

- **Rigorous companion, `B1` profile existence CAP:** [waydelyle/hou-luo-b1-rigorous-cap `v1.0.0`](https://github.com/waydelyle/hou-luo-b1-rigorous-cap/tree/v1.0.0), [doi:10.5281/zenodo.25762145](https://doi.org/10.5281/zenodo.25762145) (rigorous whole-line `R` existence, smoothness, positivity, and local uniqueness of `B1`). Its certificate and frozen center are bundled in `cap/b1/`, so the six certificates here can be rebuilt and checked without it. Rebuilding the `B1` existence proof itself requires the companion source.
- **Numerical precursor, `B1` to `B8` hierarchy:** [waydelyle/hou-luo-unstable-blowup-hierarchy `v1.0.0`](https://github.com/waydelyle/hou-luo-unstable-blowup-hierarchy/tree/v1.0.0), [doi:10.5281/zenodo.25756826](https://doi.org/10.5281/zenodo.25756826) (high-precision numerical profiles and spectra for branches `B1` through `B8`, without a computer-assisted proof). The branches and approximate growth rates were first computed there. The present repository certifies three of those speeds and four of those eigenvalues, with `B1` existence imported from the rigorous companion.

## Scope and Strict Disclaimers (Section 13)

The theorems proved in [paper/theorem_and_proof.md](paper/theorem_and_proof.md) are intentionally stated with strict mathematical boundaries:

1. **Lower bounds on Morse index only:** We prove `ind(B1) >= 1`, `ind(B2) >= 2`, and `ind(B3) >= 1`. Exact Morse indices are **not** claimed (excluding additional eigenvalues with `Re(mu) > 0` requires a large-`|mu|` resolvent bound and a verified contour count).
2. **Linear instability only:** All spectral theorems concern the linearized self-similar operator `L_{W^*}` at fixed `c`. Nonlinear instability is **not** proved (the profiles and eigenmodes have infinite energy).
3. **Local uniqueness only:** All uniqueness statements hold within the certified closed balls (`r*`) around the explicit piecewise-polynomial centers; global uniqueness or completeness of the hierarchy is **not** claimed.
4. **No rigorous claims on `B4` through `B8` or uncertified eigenvalues of `B3`:** Numerical eigenvalues near `0.4016` and `0.1600` for `B3` and all higher branches `B4` through `B8` are outside the scope of these certificates.
5. **Software dependence:** Numerical inequalities are certified via C Arb ball arithmetic through `python-flint 0.9.0` and examined by four complementary scripts in `verification/`. No single script checks everything. This is a software-dependent computer-assisted proof, not a formal proof checked by a proof-assistant kernel.

## Summary of Certified Radii-Polynomial Bounds

All six whole-line `R` certificates satisfy `Z_0 + Z_1 < 1`, `p(r_0) < 0`, `p(r*) < 0`, and contraction `Z_0 + Z_1 + Z_2 r* < 1` in rigorous `flint.arb` arithmetic. The table shows shortened, approximate displays with directed rounding: `Z_0 + Z_1`, `r_0`, `p(r_0)`, and `p(r*)` are rounded upward. The polynomial bounds belong to the full stored radii, not to the shortened ones. The JSON certificates hold the full decimals.

| Certificate | Norm | Nodes `N` | `Z_0 + Z_1` (up) | `r_0` (approx., up) | `p(r_0) <` | `r*` | `p(r*) <` | Certified Interval (outward) |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `cap/b2_cap_certificate.json` | `X` | 1120 | 0.238654 | 1.416e-12 | -5.39e-13 | 1e-7 | -6.72e-8 | `c_2 in [2.286764842246528, 2.286764842254920]` |
| `cap/b3_cap_certificate.json` | `X_alpha` | 1749 | 0.293457 | 6.333e-11 | -2.21e-11 | 1e-8 | -2.08e-9 | `c_3 in [2.210916421721171, 2.210916422096460]` |
| `cap/b1_eigen_cap_certificate.json` | `X` | 877 | 0.107433 | 6.031e-13 | -3.98e-14 | 1e-7 | -8.91e-8 | `lam_1(B1) in [0.373846860274966, 0.373846860278541]` |
| `cap/b2_1_eigen_cap_certificate.json` | `X` | 1120 | 0.135873 | 1.220e-8 | -7.79e-10 | 1e-7 | -7.65e-8 | `lam_1(B2) in [0.573931882722404, 0.573931954972756]` |
| `cap/b2_2_eigen_cap_certificate.json` | `\|\|.\|\|_mom` | 1120 | 0.747939 | 8.230e-6 | -1.47e-7 | 1e-4 | -2.23e-5 | `lam_2(B2) in [0.226765605619888, 0.226765637766138]` |
| `cap/b3_1_eigen_cap_certificate.json` | `X` | 1506 | 0.292317 | 4.158e-6 | -9.49e-8 | 9.999999e-6 | -1.90e-6 | `lam_1(B3) in [0.662118739234480, 0.662143376655012]` |

For `B3` mode 1, `9.999999e-6` is the conservative radius used in the manuscript. The certificate stores `r_star = 0.000009999999999999999998`, which is strictly below `1e-5`, and its `Z_2` bound is validated on the ball of radius `1e-5`. The bound `p < -1.90e-6` holds at both the stored and the conservative radius.

For `B2` mode 2 (`cap/b2_2_eigen_cap_certificate.json`), the Banach norm is `||h||_mom = max(||h||_alpha, 512 |l(h)|)` (documented explicitly in the certificate `"banach_space"` field), so the eigenvalue half-width is `r_0 / 512`.

## Repository Layout

- [paper/theorem_and_proof.md](paper/theorem_and_proof.md): Complete arXiv-ready mathematical manuscript (Sections 1 to 13, Lemmas 1 to 4 and 6 to 10, Propositions 5 and 11, Theorems 1 to 4, and references).
- [cap/](cap/): Self-contained production `flint.arb` CAP suite (`prove_all.sh`, `prove.sh`, `run.py`, `bonus.py`, `assemble.py`, `checks.py`, `eigen_audit.py`, `profile/`, `b1/`, `b2/`, `b3/`, `eigen_b1/`, `eigen_b2_1/`, `eigen_b2_2/`, `eigen_b3_1/`, certificates, `SHA256SUMS.derived`, and derivations).
- [verification/](verification/): Four complementary scripts with zero solver imports. Each covers a different part of the argument, and no single script checks everything:
  - [verification/verify_certificates.py](verification/verify_certificates.py): Standalone 50-dps Arb certificate verifier (9 self-tests, all 7 certificates). It rechecks the core radii polynomial at `r_0` and that each real eigenvalue interval lies in `(0, 1)`. It does not recheck the polynomial at `r*` or the reported gaps to all five symmetry values.
  - [verification/cleanroom_verify.py](verification/cleanroom_verify.py): Zero-trust clean-room verifier (AST zero-import self-audit, panel continuity, Hilbert convolutions, RK6 transport, polynomials at `r_0` and `r*`, cross-certificate linkage, and the gaps to all five symmetry values). It runs 8 negative controls on a fresh checkout and 9 after matrix regeneration, when the matrix spot checks also become active.
  - [verification/independent_ode_eigen_check.py](verification/independent_ode_eigen_check.py): Physical-space Hilbert integral with raw profile ODE (1.1) and linearized eigenpair (1.2) residuals at 20 off-node points per case. These residuals are sampled diagnostics: they are reported and tested for finiteness, not against a smallness threshold. The script also samples the angle between the two `B2` eigenfunctions, rechecks the exported radii polynomials and symmetry gaps, and runs 5 negative controls.
  - [verification/symbolic_check.py](verification/symbolic_check.py): Exact SymPy verification of selected identities (zero remainder): Lemma 6(i), the Lemma 7 coefficients (taking (6.2) as input for profiles), and the homogeneous-solution identity in Lemma 10. It does not check Proposition 11, the simplicity proof.
- [figures/](figures/): Publication diagnostic figure (`diagnostic.png`) and generator (`make_diagnostic.py`).
- [SHA256SUMS](SHA256SUMS): SHA-256 manifest of all tracked repository files except the manifest itself.
- [.zenodo.json](.zenodo.json): Academic metadata for archival release.

## Quick Verification & Full Reproduction

Install dependencies:

```sh
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

Verify file integrity and run the complementary verification scripts immediately after cloning:

```sh
# 1. File integrity (SHA-256 of all tracked artifacts)
shasum -a 256 -c SHA256SUMS

# 2. Standalone Arb certificate verifier (9/9 self-test + 7/7 certificates)
.venv/bin/python -B verification/verify_certificates.py --all

# 3. Selected symbolic identities from Lemmas 6, 7, and 10 (SymPy, 0 remainder)
.venv/bin/python -B verification/symbolic_check.py

# 4. Sampled physical-space residual diagnostics, plus exported polynomial and gap checks
.venv/bin/python -B verification/independent_ode_eigen_check.py

# 5. Extra production negative controls (58 rejections, including eigen_b3_1; one optional
#    digest check is added when the derived matrix_data.json files are present)
(cd cap && ../.venv/bin/python -B checks.py)

# 6. Clean-room audit (8 negative controls on a fresh checkout; 9, plus the matrix-B LU
#    columns, after ./prove_all.sh)
.venv/bin/python -B verification/cleanroom_verify.py
```

To rebuild all derived `matrix_data.json` caches (50 MB to 197 MB each, git-ignored due to GitHub's 100 MB limit) from the bundled `proposal.json` files and verify byte-identical replay (~15 min wall time on 4 CPU cores):

```sh
cd cap
PYTHON=../.venv/bin/python ./prove_all.sh
shasum -a 256 -c SHA256SUMS.derived
PYTHON=../.venv/bin/python ./prove_all.sh --replay
```

## Prior Literature

- J. Chen, T. Y. Hou, and D. Huang, *Asymptotically self-similar blowup of the Hou-Luo model for the 3D Euler equations*, Ann. PDE 8 (2022), article 24, `arXiv:2106.05422` (ground-state `B0` profile CAP).
- D. Huang, X. Qin, X. Wang, and D. Wei, *Exact self-similar finite-time blowup of the Hou-Luo model with smooth profiles*, `arXiv:2308.01528` (existence of smooth self-similar profiles, without locating the specific unstable branches treated here).
- Y. Wang et al., *Discovery of unstable singularities*, `arXiv:2509.14185` (numerical PINN computation of unstable self-similar blow-up solutions for three model families: Cordoba-Cordoba-Fontelos (CCF), incompressible porous media (IPM), and Boussinesq; no whole-line computer-assisted proof, and not the Hou-Luo model).

The manuscript gives the same references together with the numerical precursor and the rigorous `B1` companion.

## Changes in v1.0.1

Documentation, figure, and proof-wording corrections only. The certificates, the programs in `cap/`, and the theorem statements are unchanged from `v1.0.0`.

- Corrected the title of `arXiv:2308.01528`, and added references and versioned companion links to the manuscript.
- Corrected the figure. In `v1.0.0`, rounding to nearest made three displayed width bounds and three displayed symmetry-gap bounds slightly false. They now use directed rounding.
- Corrected the reported verification counts and the described scope of each script.
- Made the wording of Proposition 5, the cell enclosures in Section 6, and the secant lengths in Section 10.1 precise.

## License

MIT License. Copyright (c) 2026 Wayde Lyle. See [LICENSE](LICENSE).
