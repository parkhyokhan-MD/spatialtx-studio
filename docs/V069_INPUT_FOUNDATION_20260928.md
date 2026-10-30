# v0.69 preparation — stage 1: observable input and matching contracts

This is local development, not a completed v0.69 release. Public version remains
0.68-dev and the published v0.68-beta tag/ZIP are unchanged.

## Implemented

- Shared `gene_resolution.py` provides legacy matching and canonical audit rules.
  Scorers use the common resolver through `_gene_indices`; audit imports the same
  canonicalization functions. Existing public imports remain compatible.
- Legacy scoring still uses uppercase, first-feature matching. No new aliases,
  Ensembl mapping, summation, clipping or normalization are silently applied.
- Reliability coverage adds six fields identifying the actual scorer rule,
  present count, missing genes, selected feature indices, ambiguous genes and
  disagreement with the canonical audit. Existing canonical coverage fields are
  preserved; they are not proof that those genes contributed to the score.
- Main Mapper parameter logs record the X source, automatic scale heuristic,
  actual transform, feature names used/missing, and complete scoring options.
  Scale is explicitly unspecified, not asserted to be counts/log data.
- Main Mapper has `Load Main Mapper parameter log...`. It restores C/S lists,
  thresholds, smoothing, normalization, perturbation grid and log preference from
  newly exported logs. It does not restore paths, launch analysis, or claim to
  restore QUBO seeds, H/V, Comparative or the entire session. Invalid schema or
  unsupported layer/scale/matching contracts are rejected before UI mutation.
- Existing QUBO stale-candidate protection runs after preset loading.

## Verification

Final pre-packaging full suite: all 298 tests passed in 117.421 seconds, including
the two UI preset-import tests. Existing Tk teardown and AnnData index warnings remain.
`git diff --check` passed.

Real GSE316402 six-pair workflow completed with Balance regression PASS.
Compared with the validated P0 run: 26 of 27 top-level CSV files byte-identical.
Only `reliability_gene_coverage.csv` gains six columns; every pre-existing column
in all CSV files is exactly unchanged. H/V context retains 84 rows, 74 supported
and 10 insufficient, with all p/FDR unavailable.

Comparison script outside the repository: `work/verify_v069_foundation.py`.
Results: `work/v069_validation/comparative_multi_pair/input_audit_20260928`.

## Not yet implemented — required before calling v0.69 complete

1. Explicit X/layer and raw/log/processed choices consistently wired through Main
   Mapper, comparative analysis, H/V, QUBO and advanced analysis, including cache
   identity. Do not expose a selector that only affects one computation pathway.
2. Canonical scoring migration and explicit duplicate-feature/alias-cycle policy.
   Stage 1 reveals matching discrepancies; it does not eliminate them by changing
   existing scores. Keep old/new policies distinguishable and measure all changes.
3. Full-session preset including context/seed settings, with safe import behavior.
4. Fresh installation check, version/name alignment, new screenshots and packaging.

Spatial-null calibration remains a separate later task. Existing statistical
limitations remain; additional audit information does not validate inference.
