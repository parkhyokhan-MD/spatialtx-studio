# v0.7.0-beta — Program-zero diagnostics and interpretation guidance

Candidate prepared 2026-10-30; not yet published by this workflow.

- New Detection & guidance tab in Multi-Pair Reliability, with Pre/Post rows and
  selected-row guidance. Optional Reliability remains off by default.
- Additive pair-summary fields: per-role detection_valid_n, detection_invalid_n,
  detection_basis, detection_status, C_zero_n/fraction, S_zero_n/fraction,
  both_zero_n/fraction. These describe program Activity, not gene-level counts.
- Explicit unknown/older-result handling and reset before a new run.
- Interpretation explains numerical support versus biological validity,
  non-detection versus absence, near-zero differences, and Balance background
  dependence. No new thresholds or changes to underlying score formulas.
- Preserves the closed 0.69 scope and its input-selector guards.

## Limitations

This is an incremental research beta, not the complete external-validation
roadmap. No GUI sensitivity runner or gene-level detection audit is included.
Existing bootstrap/permutation results describe spot distributions, not patient
inference or treatment effects. The Wu pilot and count-loss experiments are
exploratory; they do not establish clinical performance.

See docs/VALIDATION_V070_BETA_20261030.md for executed checks and remaining
acceptance checks. Historical screenshots are retained as historical examples.
