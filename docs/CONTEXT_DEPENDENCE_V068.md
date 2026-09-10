# v0.68-dev: H/V Context-dependence audit

P0 follow-up (2026-09-10): the context source/support/inference contract below is unchanged. Legacy metric inference gating and paired-axis matrix preservation have now been corrected; see [P0 report](P0_STABILIZATION_20260910.md). The original development verification remains historical.

Development documentation: 2026-09-09. Local development build; not a published release or a biological validation study. Research use only, not for clinical decisions.

## Purpose and boundaries

The new audit asks whether existing C/S-derived metrics and observational H/V contexts vary together **within the same slide**. It does not create new opposing-pole axes, orthogonalize scores, merge evidence into a composite score, or test treatment response. H is hypoxia-associated expression context; V is an endothelial/angiogenic expression proxy, not measured oxygenation, perfusion, or vascularity.

With both H and V enabled, each completed slide has seven requested comparisons: B-H, B-V, A-H, A-V, D-H, D-V, and H-V. Pre and Post are calculated separately. Six completed pairs therefore produce 12 slide audits and 84 requested comparison rows, not 84 independent specimens. One enabled context produces three rows per slide. Requested but unavailable contexts retain rows with explicit QC reasons.

There is no Pre/Post spot matching, registration, pooled-patient correlation, or spot-wise subtraction. The new `Context dependence` tab is distinct from the existing `Axis dependence` tab: the latter needs at least two paired-pole axes, whereas the default workflow has only `FRAME2.6_CS`. It now explains `insufficient_paired_axes` instead of implying that an empty table is a successful multi-axis calculation.

## Source contract

| Metric | Existing source used by the new audit |
|---|---|
| B | Legacy signed Balance, from the existing signed C/S arrays; its own finite-input mask is retained. |
| A | Existing nonnegative Activity, `C_activity + S_activity`, using the separate pre-z-score program abundance. |
| D | Existing Direction, `(C_activity - S_activity) / (A + epsilon)`, only where defined. |
| H, V | Existing aligned `H_expr_raw` / `V_expr_raw` fields from the same sample cache: non-centered and unsmoothed. |

Legacy B is **not** substituted into the numerator of D: signed Balance and nonnegative Activity sources have different domains. H/V `raw` means the existing non-centered program output, not necessarily original counts. Its recorded normalization method can reflect the inherited input-scale heuristic. The audit does not redo normalization or silently switch to centered/smoothed H/V when a raw context is unavailable. Changing context smoothing does not change the source contract for this audit.

The long export records `score_source_i/j`, `score_scale_i/j`, source status, source-valid spot counts/fractions, and the common-valid count/fraction. Scores, masks, spatial metrics, Type A/B/C candidate labels, and specimen comparability are not transformed by this audit.

## Support and source QC

For each comparison, correlations use the intersection of the two source masks on the same slide. B uses its legacy finite-input mask; A requires valid nonnegative Activity inputs; D additionally requires defined, finite Direction; H/V require finite raw context values.

Default eligibility requires:

- Each source and their intersection have at least 30 valid spots and cover at least 80% of **all spots in that slide**.
- D also passes the existing Direction-support gate, including at least 30 defined spots and an 80% defined fraction among valid Activity inputs. The new common-support denominator remains all slide spots and is not replaced by this conditional denominator.
- Source gene coverage is known and at least 80%. B/A/D use the minimum of the existing actual scorer's C and S coverage; H/V use the existing context audit's coverage. Below 50% is `low_gene_coverage`; 50% to below 80% is `partial_gene_coverage`; unknown coverage is explicit. These sources do not use the separate canonical audit to override actual scorer coverage.
- Both variables have sufficient finite variation for a correlation. Constant values are undefined, not zero correlation.

These thresholds are `ReliabilityConfig` settings. Finite descriptive coefficients can remain visible with as few as three common spots, even when support or coverage fails; their `support_eligible` flag is then false. Always read the flag and `qc_reason` beside a coefficient. `source_unavailable` also covers a source that exists numerically but does not meet the source-coverage policy.

`warning_high_dependence` is used when eligible absolute Pearson or Spearman correlation reaches 0.80 by default. This is a QC warning, not a hard error or a declaration that one program is invalid; biological coupling is possible. `support_eligible=True` means the data meet this support policy, **not** that a statistical test is justified.

## Why p-values and FDR are N/A

All new context rows have `inference_eligible=False` and `inference_reason=spatial_null_not_calibrated`. `permutation_p_value` and `bh_fdr` remain missing; the GUI says `p/FDR: N/A — spatial_null_not_calibrated`.

The new engine calculates descriptive Pearson and Spearman coefficients only. It does not treat correlated spatial spots as independent inferential units or run an ordinary spot permutation to manufacture a p-value. A spatially appropriate null and its calibration would be a separate implementation/validation task. A large coefficient, a QC PASS, or many spots does not establish specimen-level association, causality, treatment effect, or clinical utility.

## Where to see it

1. Open **Comparative Analysis → Multi-Pair Pre/Post** and select the Pre/Post inputs.
2. Enable **H hypoxia-associated expression context** and/or **V endothelial/angiogenic expression proxy**.
3. Check **Enable v0.68-dev Reliability Layer (additive sidecars)** and run **Run Multi-Pair Comparison**. Reliability remains default-off. For programmatic runs, `dependence_qc` must also be enabled.
4. Open **v0.68-dev Reliability → Context dependence**. Read the per-slide correlations together with counts, coverage/source statuses, support eligibility, and reasons.
5. In **Figure**, select **H/V context dependence — descriptive correlations**. Use **Open results folder** for the full exported tables.

Disabled, not requested, unavailable, insufficient-support, and calculation-error states are explicitly described. Rerunning clears stale tables/figures. The completion status and Status log expose Reliability/Context calculation errors even if the underlying legacy pair analysis passed; a legacy pair `PASS` alone is not success of every optional layer.

## New output files

Files are written at the Multi-Pair run directory root when the Reliability Layer is enabled:

| File | Contents |
|---|---|
| `context_dependence_long.csv` | One row per requested comparison per slide, including correlations, source/domain provenance, support QC, and unavailable inference. |
| `context_dependence_matrix.csv` | Sample-keyed long-form matrix cells, with both correlation types and QC. Each B/A/D/H/V matrix has 25 cells; seven requested comparisons appear symmetrically. Diagonal and unrequested B-A/B-D/A-D cells remain missing. |
| `context_dependence_qc.json` | Run status/reason, requested contexts, thresholds, errors, row/sample counts, output policy, and inference restrictions. |
| `context_dependence_heatmap.png` | Separate slide panels with fixed -1 to +1 color scale; lower triangle Pearson, upper triangle Spearman. |

The sample key preserves `pair_label`, `sample_role`, and `sample_id`; the integrated workflow uses `pair_label:role` as the sample ID. It does not overwrite earlier slides with the last sample's matrix. Duplicate comparisons within the same sample are rejected. The figure displays up to 12 slides; CSV retains all supplied sample rows.

Gray `--` cells are unmeasured or undefined, not zero. A dagger marks a finite displayed coefficient with insufficient support or low QC. A star marks high-dependence QC warnings, **not statistical significance**. CSV missing numeric values are empty fields, JSON non-finite values are null; values are never imputed to zero. A completely empty audit produces schema-preserving tables and a status placeholder figure, not fabricated correlations.

If the optional heatmap cannot be saved, completed context CSVs and a QC JSON with `export_error` are retained. Legacy result exports continue, and the GUI completion/status log reports the error. A partially written PNG is not registered as a successful result.

With Reliability disabled, no new context sidecars are emitted. With Reliability enabled but contexts not requested, the files explicitly report `not_requested`. Run metadata also records the context audit and environment summary. The existing v0.65 Reliability schema and established analysis outputs remain separate.

## Known issues not solved by this addition

This is a focused integration, not a complete reliability/statistics redesign:

- The inherited automatic input-scale heuristic can choose transformations using values outside the selected gene programs. Explicit input-scale/layer provenance and a versioned preprocessing contract remain priorities.
- Actual score calculation and canonical gene auditing still have different gene-matching rules. This audit uses actual scorer/context coverage conservatively; it does not implement a shared gene resolver or repair every prior coverage output.
- P0 has corrected legacy Activity/CA_strength support-gate bypass and the associated BH pathways. This does not validate the existing iid spatial-spot inference model.
- Existing iid spot bootstrap/permutation procedures are not replaced by a calibrated spatial null. Their historical outputs must not be interpreted as validated specimen-level treatment inference.
- Existing classification-threshold boundary behavior, GUI pre-deduplication before strict audit, and Activity's lack of library-depth normalization are unchanged.
- P0 has corrected the dormant legacy multi-axis matrix overwrite path using sample-keyed matrices, without adding new scientific axes.

The v0.65 documents and screenshots below this build's README notice are historical records. Their old validation counts and methodological descriptions are not evidence that these new or remaining paths were validated. Development verification results belong in the separate implementation/validation report.
