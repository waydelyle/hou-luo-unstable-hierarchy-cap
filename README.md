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

- **Companion `B1` Profile Existence CAP:** [waydelyle/hou-luo-b1-rigorous-cap](https://github.com/waydelyle/hou-luo-b1-rigorous-cap) (rigorous whole-line `R` existence, smoothness, positivity, and local uniqueness of `B1`; its frozen inputs are bundled in `cap/b1/` so this repository is 100% standalone).
- **Numerical `B1` to `B8` Unstable Blow-Up Hierarchy:** [waydelyle/hou-luo-unstable-blowup-hierarchy](https://github.com/waydelyle/hou-luo-unstable-blowup-hierarchy) (high-precision numerical profiles and spectra for branches `B1` through `B8`).

## Scope and Strict Disclaimers (Section 13)

The theorems proved in [paper/theorem_and_proof.md](paper/theorem_and_proof.md) are intentionally stated with strict mathematical boundaries:

1. **Lower bounds on Morse index only:** We prove `ind(B1) >= 1`, `ind(B2) >= 2`, and `ind(B3) >= 1`. Exact Morse indices are **not** claimed (excluding additional eigenvalues with `Re(mu) > 0` requires a large-`|mu|` resolvent bound and a verified contour count).
2. **Linear instability only:** All spectral theorems concern the linearized self-similar operator `L_{W^*}` at fixed `c`. Nonlinear instability is **not** proved (the profiles and eigenmodes have infinite energy).
3. **Local uniqueness only:** All uniqueness statements hold within the certified closed balls (`r*`) around the explicit piecewise-polynomial centers; global uniqueness or completeness of the hierarchy is **not** claimed.
4. **No rigorous claims on `B4` through `B8` or uncertified eigenvalues of `B3`:** Numerical eigenvalues near `0.4016` and `0.1600` for `B3` and all higher branches `B4` through `B8` are outside the scope of these certificates.
5. **Software dependence:** Numerical inequalities are certified via C Arb ball arithmetic through `python-flint 0.9.0` and audited by the four independent verification suites in `verification/`.

## Summary of Certified Radii-Polynomial Bounds

All six whole-line `R` certificates satisfy `Z_0 + Z_1 < 1`, `p(r_0) < 0`, `p(r*) < 0`, and contraction `Z_0 + Z_1 + Z_2 r* < 1` in rigorous `flint.arb` arithmetic:

| Certificate | Norm | Nodes `N` | `Z_0 + Z_1` | `r_0` | `p(r_0) <` | `r*` | `p(r*) <` | Certified Interval (outward) |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `cap/b2_cap_certificate.json` | `X` | 1120 | 0.238654 | 1.416e-12 | -5.39e-13 | 1e-7 | -6.72e-8 | `c_2 in [2.286764842246528, 2.286764842254920]` |
| `cap/b3_cap_certificate.json` | `X_alpha` | 1749 | 0.293457 | 6.333e-11 | -2.21e-11 | 1e-8 | -2.08e-9 | `c_3 in [2.210916421721171, 2.210916422096460]` |
| `cap/b1_eigen_cap_certificate.json` | `X` | 877 | 0.107433 | 6.031e-13 | -3.98e-14 | 1e-7 | -8.91e-8 | `lam_1(B1) in [0.373846860274966, 0.373846860278541]` |
| `cap/b2_1_eigen_cap_certificate.json` | `X` | 1120 | 0.135873 | 1.219e-8 | -7.79e-10 | 1e-7 | -7.65e-8 | `lam_1(B2) in [0.573931882722404, 0.573931954972756]` |
| `cap/b2_2_eigen_cap_certificate.json` | `\|\|.\|\|_mom` | 1120 | 0.747939 | 8.229e-6 | -1.47e-7 | 1e-4 | -2.23e-5 | `lam_2(B2) in [0.226765605619888, 0.226765637766138]` |
| `cap/b3_1_eigen_cap_certificate.json` | `X` | 1506 | 0.292317 | 4.157e-6 | -9.49e-8 | 1.0e-5 | -1.90e-6 | `lam_1(B3) in [0.662118739234480, 0.662143376655012]` |

For `B2` mode 2 (`cap/b2_2_eigen_cap_certificate.json`), the Banach norm is `||h||_mom = max(||h||_alpha, 512 |l(h)|)` (documented explicitly in the certificate `"banach_space"` field), so the eigenvalue half-width is `r_0 / 512`.

## Repository Layout

- [paper/theorem_and_proof.md](paper/theorem_and_proof.md): Complete arXiv-ready mathematical manuscript (Sections 1 to 13, Lemmas 1 to 10, Propositions 5 and 11, Theorems 1 to 4).
- [cap/](cap/): Self-contained production `flint.arb` CAP suite (`prove_all.sh`, `prove.sh`, `run.py`, `bonus.py`, `assemble.py`, `checks.py`, `eigen_audit.py`, `profile/`, `b1/`, `b2/`, `b3/`, `eigen_b1/`, `eigen_b2_1/`, `eigen_b2_2/`, `eigen_b3_1/`, certificates, `SHA256SUMS.derived`, and derivations).
- [verification/](verification/): Four independent verification scripts with zero solver imports:
  - [verification/verify_certificates.py](verification/verify_certificates.py): Standalone 50-dps Arb certificate verifier (positive and negative controls, all 7 certificates).
  - [verification/cleanroom_verify.py](verification/cleanroom_verify.py): Zero-trust clean-room verifier (AST zero-import self-audit, panel continuity, Hilbert convolutions, RK6 transport, cross-certificate linkage, symmetry exclusion, and 9 negative controls).
  - [verification/independent_ode_eigen_check.py](verification/independent_ode_eigen_check.py): Independent physical-space Hilbert integral, raw profile ODE (1.1) and linearized eigenpair (1.2) residual checks, `B2` eigenfunction linear independence, and 5 negative controls.
  - [verification/symbolic_check.py](verification/symbolic_check.py): Exact SymPy verification of Lemmas 6, 7, and 10 (zero remainder).
- [figures/](figures/): Publication diagnostic figure (`diagnostic.png`) and generator (`make_diagnostic.py`).
- [SHA256SUMS](SHA256SUMS): SHA-256 manifest of all tracked repository files.
- [.zenodo.json](.zenodo.json): Academic metadata for archival release.

## Quick Verification & Full Reproduction

Install dependencies:

```sh
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

Verify file integrity and run all independent verification suites immediately after cloning:

```sh
# 1. File integrity (SHA-256 of all tracked artifacts)
shasum -a 256 -c SHA256SUMS

# 2. Standalone Arb certificate verifier (9/9 self-test + 7/7 certificates)
.venv/bin/python -B verification/verify_certificates.py --all

# 3. Symbolic verification of Lemmas 6, 7, and 10 (SymPy, 0 remainder)
.venv/bin/python -B verification/symbolic_check.py

# 4. Independent physical-space ODE, eigenpair, and radii-polynomial checks
.venv/bin/python -B verification/independent_ode_eigen_check.py

# 5. Extra production negative controls (59/59, including eigen_b3_1)
(cd cap && ../.venv/bin/python -B checks.py)

# 6. Full clean-room audit (runs all checks; matrix-B LU columns activate after ./prove_all.sh)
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

- J. Chen, T. Y. Hou, and D. Huang, *Asymptotically self-similar blowup of the Hou-Luo model for the 3D Euler equations*, Ann. PDE 8 (2022), `arXiv:2106.05422` (ground-state `B0` profile CAP).
- D. Huang, X. Qin, X. Wang, and D. Wei, *Self-similar finite-time blowups with smooth profiles of the generalized Constantin-Lax-Majda model*, `arXiv:2308.01528`.
- Y. Wang et al., *Discovery of unstable singularities*, `arXiv:2509.14185` (numerical PINN computation of unstable self-similar blow-up branches without whole-line computer-assisted proof).

## License

MIT License. Copyright (c) 2026 Wayde Lyle. See [LICENSE](LICENSE).
