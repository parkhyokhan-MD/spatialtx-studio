# SpatialTX Studio Desktop v0.68-dev

P0 follow-up — 2026-09-10: legacy inference support/BH gates and the sample-overwriting paired-axis matrix path are corrected. Read [the P0 report](docs/P0_STABILIZATION_20260910.md) for 276-test verification and the one intentional Balance compatibility-q change. The original notes below describe the earlier snapshot; their unresolved gate/matrix items are superseded by P0, not their spatial-null/input-scale limitations.

Development notes: 2026-09-09. Local development build; not a public release. No GitHub publication is part of this change. Research use only; not for clinical decisions.

## Changes

- Connects existing Balance/Activity/Direction to H/V observational context using aligned, existing non-centered and unsmoothed H/V fields.
- Calculates seven descriptive comparisons per completed slide when both contexts are requested: B-H, B-V, A-H, A-V, D-H, D-V, H-V. Pre and Post remain separate; H/V are not redefined as opposing-pole axes.
- Adds source/common valid-spot support, actual source gene-coverage checks, constant-input handling, and explicit source/domain provenance. Finite coefficients can be shown despite failed support, with reasons and `support_eligible=False`.
- Withholds all new context p-values/FDR: `inference_eligible=False`, `spatial_null_not_calibrated`. No new iid spot permutation is introduced.
- Adds **v0.68-dev Reliability → Context dependence** and a **Figure → H/V context dependence — descriptive correlations** selection. Explains why legacy Axis dependence is empty with only one paired-pole axis.
- Adds four sample-preserving sidecars: `context_dependence_long.csv`, `context_dependence_matrix.csv`, `context_dependence_qc.json`, and `context_dependence_heatmap.png`.
- Makes optional Reliability/Context calculation errors visible in completion text and Status log instead of reporting only the legacy pair PASS count. Clears stale result displays on rerun/failure.
- Adds context-audit and environment information to enabled Multi-Pair run metadata.
- Preserves completed tables and legacy outputs if the optional context heatmap fails; reports `export_error` explicitly. Heatmaps distinguish high-dependence warnings from insufficient support and never use a star to claim significance.

The new audit is additive and default-off with the Reliability Layer. It does not change existing C/S/R, Activity/Direction definitions, masks, spatial organization, H/V maps, comparability, or Type A/B/C candidate rules. Existing v0.65 documentation and screenshots are retained as history.

## Not yet resolved

The automatic input-scale heuristic, scorer-versus-canonical gene matching, legacy Activity/CA_strength inference gates, and old iid spot statistics still require separate fixes and validation. The new audit does not correct those outputs, calibrate a spatial null, or establish specimen-level/clinical validity. The dormant legacy multi-axis matrix path is also separate from the new sample-preserving context export.

See [Context-dependence documentation](docs/CONTEXT_DEPENDENCE_V068.md) for exact inputs, support denominators, default thresholds, output semantics, GUI access, and remaining limitations. No test-count or biological-validation claim is made in these development notes; use the accompanying implementation/validation report for the verification actually performed.
