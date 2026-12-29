# Six Whole-Line Computer-Assisted Proofs (`cap/`)

This directory contains the executable `python-flint` (`flint.arb`) rigorous interval-arithmetic proof suite certifying six whole-line `R` theorems for the 1D Hou-Luo unstable blow-up hierarchy:

1. `b2_cap_certificate.json`: Existence, `C^inf(R)` smoothness, positivity, and local uniqueness of the second unstable self-similar profile `B2`.
2. `b3_cap_certificate.json`: Existence, `C^inf(R)` smoothness, positivity, and local uniqueness of the third unstable self-similar profile `B3`.
3. `b1_eigen_cap_certificate.json`: Linear instability and algebraic simplicity of `B1` (`lambda_1(B1) in (0, 1)`, Morse index `>= 1`).
4. `b2_1_eigen_cap_certificate.json`: First unstable mode of `B2` (`lambda_1(B2) in (0, 1)`).
5. `b2_2_eigen_cap_certificate.json`: Second unstable mode of `B2` (`lambda_2(B2) in (0, 1)`), strictly separated from `lambda_1(B2)` by `>= 0.347166` (Morse index `>= 2`).
6. `b3_1_eigen_cap_certificate.json`: Linear instability and algebraic simplicity of `B3` (`lambda_1(B3) in (0, 1)`, Morse index `>= 1`).

## Running the Proof Suite

Both shell entrypoints respect `${PYTHON:-python3}` (requiring `python-flint >= 0.9.0` with Python assertions enabled):

```sh
# Full end-to-end rebuild from bundled numerical proposals (~15 min wall time on 4 cores):
PYTHON=/path/to/python3 ./prove_all.sh

# Fast replay of bounds, radii-polynomials, and verification (~75 s, after matrix_data.json is built):
PYTHON=/path/to/python3 ./prove_all.sh --replay

# Extra negative controls covering all 6 certificates (including eigen_b3_1):
"${PYTHON:-python3}" -B checks.py
```

## Notes on Derived Caches and Provenance

- The six derived `*/matrix_data.json` files (50 MB to 197 MB each) exceed GitHub's per-file size limit and are excluded via `.gitignore`. Running `./prove_all.sh` regenerates all six files deterministically from the bundled `proposal.json` inputs, matching the exact SHA-256 digests recorded in `SHA256SUMS.derived`.
- The `B1` profile CAP is imported from the companion `B1` existence proof repository (`waydelyle/hou-luo-b1-rigorous-cap`); its frozen inputs (`b1/b1_cap_certificate.json`, `b1/center.json`, `b1/panels.json`) are bundled here so `eigen_b1` runs completely standalone.
- Stage-by-stage mathematical derivations are given in `profile/derivation.md` and `derivation_eigen.md`, and the unified manuscript is in `../paper/theorem_and_proof.md`.
