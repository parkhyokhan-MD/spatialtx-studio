# Changelog

All notable public and development changes to SpatialTX Studio Desktop are recorded here.

## v0.7.2 — 2026-12-17 (research preview)

- Compare activity-weighted direction contrast W, unweighted direction contrast and baseline rankings in Tissue Review. Report support for adjacent pairs.
- Inspect the current Main Mapper settings on tissue using optional local HTML export. Export spot-level review flags without changing the primary scores.
- Add a reproducible HER2ST comparison, section-level tables and the [December developer note](docs/DEV_NOTE_BOUNDARY_20261217.md).
- See [installation and scope](START_HERE_V072.md) and [release notes](RELEASE_NOTES_v0_7_2.md).

## v0.7.0-beta — 2026-10-30

- Adds Pre/Post program-zero diagnostics and selected-row guidance in the optional Reliability layer.
- Adds source-labelled zero counts/fractions to reliability pair-summary exports; legacy metrics and thresholds are unchanged.
- Documents unknown values, count-loss interpretation limits and background dependence; no new clinical or stability score.
- Python source ZIP includes installer and launcher; see START_HERE_V070_BETA.md.

## v0.69-internal — 2026-10-14 (internal scope freeze)

- Main Mapper input options are collapsed by default; custom source/scale remains visible and replays from parameter logs.
- Preserves QUBO stale-candidate protection, input/gene audit improvements, and guards for unsupported explicit-input GUI paths.
- No new score or clinical interpretation. Result-page redesign and all-path input integration remain deferred.
- Real six-pair reruns against preserved September stage1: 27/27 top-level CSVs byte-identical; Balance golden regression PASS.
- See `docs/V069_CLOSURE_20261014.md` and `START_HERE_V069_INTERNAL.md`. No GitHub publication.

## v0.68-dev P0 — 2026-09-10 (internal stabilization)

- Gated every Reliability pair/legacy-compatibility/axis inference path with independent metric support and finite-eligible-only BH correction; unsupported CI/p/FDR stay missing.
- Preserved sample/pair/role/axis identities in matrices, rejected duplicate identities, and made repeated/order-independent exports deterministic.
- Internal schema: `v0.68-p0-metric-gates-sample-matrix-v1`; no public version bump or GitHub publication.
- 276 tests passed; two six-pair runs completed; descriptive baseline unchanged. One eligible Balance compatibility q changes after four invalid internal companion p values are excluded. See `docs/P0_STABILIZATION_20260910.md` for all counts and exact changes.

## v0.68-dev — 2026-09-09 (local development)

- Connected existing B/A/D metrics to existing raw, unsmoothed H/V observational contexts, separately for each Pre/Post slide.
- Added source/common support and gene-coverage QC, provenance, sample-preserving CSV/matrix/heatmap exports, and a Context dependence UI tab.
- Withheld all new context p-values/FDR pending spatial-null calibration; coefficients are descriptive, not specimen-level treatment inference.
- Exposed optional calculation/export errors and preserved completed legacy tables when the context heatmap fails.
- Kept historical v0.65 outputs and methods separate; see `RELEASE_NOTES_v0_68_dev.md` for limitations not resolved by this focused integration.

## v0.65 — 2026-08-24

- Added three v0.65 release screenshots covering Reliability metric-level QC, score-domain audit, and the observational H/V joint-state spatial map.
- Added separate Direction and CA_fraction metric-level QC (`defined_n / valid_input_n`) so descriptive values remain visible while bootstrap CI, permutation p, and BH-FDR stay `NaN` unless both Pre and Post have at least 30 defined spots and at least 80% defined support; 50–79.9% is CAUTION and below 50% is FAIL.
- Added `reliability_metric_qc.csv`, explicit QC reasons/eligibility metadata, finite-eligible-only BH handling, GUI `p: N/A` rendering, Direction dependence gating, and internal schema `v0.65-reliability-v3-metric-qc` without changing public v0.6 outputs.
- Added an original SpatialTX Studio spatial-dot application icon, including transparent PNG and multi-size Windows ICO assets, and applied it to the Tk window/taskbar with a non-fatal fallback.
- Changed the Single Pair `Program scores — Changes` figure from non-informative centered C/S/R means to sample-level C/S/R medians; legacy mean rows remain available in exports for compatibility.
- Added an optional, default-off Multi-axis Reliability Layer to Multi-Pair Pre/Post without changing v0.6 core scoring or established output tables.
- Split the score contract: legacy Balance keeps the existing signed v0.6 C/S arrays, while Activity, Direction, and co-activation use a separately preserved pre-z-score nonnegative program mean from the same genes and missing-gene policy.
- Added explicit `NaN` handling for zero activity, negative/non-finite input status, and combined minimum-valid-count/fraction gates (`30`, `80%`, warning at `50%`) without clipping, shifting, offsets, or cohort-learned correction.
- Added optional four-state classification only when explicit Activity and Direction thresholds are supplied; no threshold is learned from the analyzed cohort.
- Added strict canonical cross-exclusivity with Ensembl-version removal and explicit alias-map support, plus per-axis/pole gene coverage QC.
- Added non-transforming inter-axis dependence QC with Pearson, Spearman, seeded permutation, and BH-FDR infrastructure.
- Added score-domain CSV/JSON diagnostics, a valid-fraction QC figure, source/domain metadata, and a default-off `v0.65 Reliability` UI tab; H/V remain observational single-pole contexts and are not reinterpreted as paired-pole axes.
- Preserved pan-cancer/default axis weight 1.0 and recorded epsilon, thresholds, KNN, bootstrap, permutation, FDR, seed, source hashes, and limitations in metadata.
- Verified the six-pair legacy Balance baseline in 72 comparisons at `rtol=atol=1e-12`; repeated seed-42 runs produced 18 byte-identical Reliability artifacts after the metric-level QC correction.
- Confirmed that the corrected nonnegative Activity source passes the default valid-spot gate in all six validation pairs; unsupported or QC-failed values remain `NA` and are excluded from conclusions.

## v0.6-beta — 2026-08-12

- Promoted the validated v0.6 development line to a public source beta and added four release screenshots.
- Added the H/V computational and audit validation layer without changing FRAME2.6, C/S scoring, spatial metrics, comparability QC, or site warnings.
- Added explicit default/user-supplied effective-program metadata and `context_gene_audit.csv` with matched, missing, expressed, coverage, scale, source, status, and warning fields.
- Added context statuses: `available`, `insufficient_gene_coverage`, `no_matched_genes`, `unsupported_expression_scale`, `graph_unavailable`, `not_requested`, and `calculation_error`.
- Retained H/V raw-median aliases and added raw mean, q75, q90, pair-pooled high-context fraction, local high-context fraction, transition enrichment, and coefficient of variation.
- Reused the existing pooled-threshold implementation separately inside each Pre/Post pair at q90.
- Expanded `context_changes.csv`, `multiaxial_pair_summary.csv`, UI H/V details, and supplemental run metadata.
- Separated legacy single-sample centered-context q80 warnings from pair-pooled raw-context q90 warnings and high fractions in Multi-Pair H/V audit exports.
- Split the Multiaxial Overview H/V area into independently scaled raw-median Delta and pair-pooled high-context fraction Delta panels so focal upper-tail changes remain visible when medians are zero.
- Changed the comparative cache schema to `v0.6-hv-validation-v1` so older cached metrics cannot be mistaken for audited output.

## v0.6-dev

- Preserved the v0.5.5 Multi-Pair implementation as a separate stable checkpoint.
- Added Multiaxial Comparative Analysis to one-to-six-pair Pre/Post comparison.
- Reused the existing H hypoxia-associated expression-context and V endothelial/angiogenic expression-proxy definitions as optional parallel paired axes.
- Kept C/S/R, FRAME2.6 masks, transition burden, default thresholds, and Type A/B/C candidate rules unchanged by H/V.
- Added QC-aware rule-based interpretation with visible Good/Caution/Low comparability and interpretation confidence beside each result.
- Added compact primary mismatch summaries from spot count, detected genes, observed counts, Q25 counts, spatial extent, tissue components, occupancy, and other available QC.
- Added `same_site`, `different_site`, and `unknown_site` metadata plus a non-excluding SITE-SHIFT WARNING.
- Added `context_changes.csv`, `multiaxial_pair_summary.csv`, `comparative_qc_summary.csv`, and `multiaxial_pair_overview.png` while preserving existing exports.
- Preserved raw Pre, Post, and Delta values; no composite response score or clinical treatment-response inference is calculated.
- Missing H/V values remain unavailable/NaN and do not fail C/S/FRAME2.6 comparison.

## v0.5.5-beta

- Added a dedicated **Multi-Pair Pre/Post** workflow for one to six independent pairs while preserving the existing Single Pair and group-comparison workflows.
- Reused the canonical pairwise C/S analysis engine for every pair; `C(x)`, `S(x)`, `R(x)=C(x)-S(x)`, spatial masks, and Type A/B/C candidate rules are unchanged.
- Added separate Pre, Post, Delta, safe percent-change, and metric-aware direction fields for C, S, R, interface, diffuse, transition burden, adjacency, and compatible topology metrics.
- Added a transparent rule-based specimen **Comparability Gate** with `Good`, `Caution`, and `Low` classifications plus auditable reasons.
- Separated Multi-Pair results into three non-composite layers: **Balance change**, **Spatial organization change**, and **Specimen reliability**; Type A/B/C transitions remain derived exploratory descriptors rather than reliability or response classifications.
- Added configurable rule-based `Minimal/Moderate/Large` pair interpretation, `regime_preserved`, reliability-aware `structure_preserved`, pair status and interpretive flags, exact rule bases, and explicit overinterpretation warnings.
- Added conservative non-blocking filename pair-ID validation with a pre-run confirmation warning and exported audit fields.
- Added compact actual spot, detected-gene, observed-count, spatial-extent, tissue-component, and occupancy comparisons with technical, sampling/geometry, and composition-proxy reasons separated.
- Split the comparative raw-delta overview into independent **Primary spatial-state summary metrics** and **Topology / component complexity metrics** panels, each with its own x-axis and numeric value labels, so large topology-density changes do not flatten fraction/score changes.
- Added an optional pooled-sample-scale standardized two-panel overview for eligible group analyses; raw Delta remains the default and pairwise standardized values are not invented.
- Centralized comparability thresholds in `ComparabilityConfig`; technical, sampling, occupancy, gene-coverage, and geometry differences drive the primary gate, while C/S composition proxies remain secondary.
- Added pair-isolated error handling so unreadable, corrupted, non-spatial, or otherwise failed pairs do not terminate other valid pairs.
- Retained `pair_results.csv` and added layer-specific tables, `pair_interpretation_summary.csv`, `comparability_details.csv`, and `overview_interpretation.csv`, alongside detailed QC, cohort summary, reproducibility metadata, and three-layer figures.
- Added an in-application **Rules & interpretation** reference with exact Good/Caution/Low comparability logic, current thresholds, Delta and C/S/R reading guidance, missing-QC behavior, and research-only interpretation limits.
- Added descriptive cohort counts without treatment-response, efficacy, responder, drug-sensitivity, or predictive-performance labels.
- Corrected side-by-side R-map footer spacing so the transition-outline legend and run metadata no longer overlap.
- Did not add AI/ML, new biological axes, comparative QUBO, quantum backends, registration, or spot-wise subtraction.
- Outputs remain exploratory and are not intended for diagnosis, treatment selection, or clinical decision-making.

## v0.5-beta

- Improved pairwise Comparative Analysis sample selection for long directories: filename-first Sample A/B labels, duplicate-name disambiguation, and separate read-only full-path fields now keep the selected H5AD files identifiable in narrow windows.
- Removed the filename-based A1 pre/post pair scanner from the Advanced / Experimental UI while retaining its backend for compatibility; renamed A3 as a non-spatial Reference/Target expression candidate contrast and added direct H5AD browse controls.
- Redesigned Comparative Analysis visualization around a centralized ordered metric registry and category-specific figures so incompatible raw counts, fractions, scores, and ratios no longer share one primary axis.
- Added sample-scale exports and warnings for valid/in-tissue spots, tissue area proxy, tissue graph components, coordinate extent, and nearest-spot spacing.
- Preserved raw topology counts and added per-spot, per-in-tissue-spot, per-tissue-component, transition-spot, and normalized fragmentation metrics.
- Added ordinary and symmetric percent changes with zero/near-zero reference protection; group-only standardized deltas use pooled sample scale, while pairwise z-scores are not invented.
- Replaced the sparse pairwise 3 by 3 regime heatmap with a descriptive transition card; paired mode retains the count and row-percentage matrix.
- Added explicit R-map fill/outline legends, a category-grouped standardized heatmap, sample-scale figure, relative-change figure, and compact exploratory summary card.
- Deprecated centered H/V sample means for comparative interpretation while retaining them for compatibility; added pooled-threshold non-centered distribution, transition-enrichment, and variability summaries when supported by the input expression scale.
- Added six new comparative CSV exports while preserving previous filenames and raw values.

- Added a path-agnostic **GEO Flat Visium Directory** importer mode alongside the two existing standard-folder modes.
- Added exact full-prefix grouping, deterministic inventory, strict duplicate/dimension/orientation/position/scalefactor validation, gzip support, arbitrary input/output paths, read-only source handling, privacy-conscious H5AD provenance, portable output-relative image references, and collision-safe batch conversion.
- Added editable, explicitly confirmed comparative-manifest handoff; unconfirmed filename inference never creates active pair/group assignments.
- Added `spatialtx import-geo-flat` and `spatialtx-import-geo-flat` CLI entry points plus inventory, validation, log, and conversion-summary reports.
- Added a separate Comparative Analysis workspace for pairwise, paired-group, unpaired-group, and manifest-based comparisons.
- Reused the canonical single-sample C/S scoring engine and sample-level metrics without changing Main Mapper behavior.
- Added clearly directed `Target - Reference` deltas, robust group summaries, effect sizes, seeded bootstrap confidence intervals, Wilcoxon/Mann-Whitney defaults, optional explicit t tests, and Benjamini-Hochberg FDR.
- Added descriptive, confidence-flagged Type A/B/C candidate regime transition/distribution summaries.
- Added fresh comparative figures, cautious rules-based summaries, HTML/PDF reports, CSV/JSON exports, input hashes, software-environment metadata, warnings, and failed-sample manifests.
- Added memory preflight, content-addressed sample-summary caching, large-batch warnings, responsive GUI execution, and safe partial export on cancellation.
- Kept H_expr and V_expr optional and observational only; they do not modify C/S/R, masks, transition burden, or regime labels.
- No spatial registration or spot-wise subtraction is performed.
- Candidate discovery, ligand-receptor analysis, comparative QUBO, AI interpretation, literature search, and multi-axis modeling were not added.
- Outputs remain exploratory and are not intended for diagnosis, treatment selection, or clinical decision-making.

## v0.4.1-beta

- Added a read-only in-app Spatial Graph Results viewer for existing generated PNG figures.
- Added automatic post-run navigation, sample/figure selection, previous/next navigation, and fit-to-window image display.
- Added H_expr/V_expr context QC summaries, failed/cancelled sample summaries, and direct access to existing result tables.
- Updated the application version from v0.4-beta to v0.4.1-beta.
- Preserved Main Mapper scoring, C/S/R/G definitions, Type A/B/C rules, H_expr/V_expr calculations, graph construction, permutation statistics, output schema v0.4, existing filenames, and CLI behavior.
- Outputs remain exploratory and are not intended for diagnosis, treatment selection, or clinical decision-making.

## v0.4-beta

- Enforced mutually exclusive C-side and S-side gene programs across Main Mapper, CLI, Advanced Analysis, Spatial Graph, adaptive selection, and QUBO follow-up analysis.
- Added canonical gene normalization (trim, uppercase, empty removal, order-preserving within-program de-duplication) and hard-error overlap validation in both UI preflight and the common scoring engine.
- Added adaptive/QUBO opposite-side candidate exclusion, final overlap revalidation, and machine-readable validation/exclusion provenance.
- Added Gene Composition validation metadata and prevented the same gene from being emitted under both programs.
- Prepared a source-based v0.4-beta stabilization copy from the public v0.3-beta baseline while preserving the original v0.4-dev working copy.
- Preserved the Main Mapper / Import-Convert / Advanced Analysis separation introduced in v0.3-beta.
- Kept Main Mapper centered on AnnData `.h5ad` input.
- Kept raw-format handling in Import / Convert before analysis.
- Added optional Spatial Graph and Neighborhood Analysis under Advanced Analysis.
- Added reusable sparse spatial graph engine with physical radius, Visium lattice, and symmetric KNN graph builders.
- Added graph QC metrics, graph metadata, and stable AnnData `obsp`/`uns` storage for SpatialTX graph outputs.
- Added optional `H_expr` hypoxia-associated expression context field and `V_expr` endothelial/angiogenic expression proxy.
- Added categorical neighborhood enrichment, binary-mask association, and continuous edge-interaction statistics with seeded permutation nulls.
- Added structured v0.4 graph/neighborhood/context/figure exports and documentation.
- Rejects graph runs that contain no usable spatial edges instead of exporting misleading depletion labels.
- Records requested and effective graph methods plus the effective fallback radius when Visium lattice detection falls back to a radius graph.
- Uses the same active H/V context field for maps, high-state masks, and continuous edge statistics when graph smoothing is enabled.
- Added multi-seed QUBO stability analysis with selection frequency, consensus core genes, deterministic exact-k consensus, pairwise overlap, R-field agreement, interface-mask agreement, regime agreement, and objective-stability exports.
- Changed the development optimizer iteration default from 300 to 1,000 while preserving explicit user control and the reproducible single-seed workflow.
- Added Python launcher (`py -3`) fallback to the Windows install and run batch files.
- Added non-mutating H5AD input audit with preprocessing/platform guesses, matrix/coordinate/tissue checks, library summaries, warnings, AnnData metadata, and sample-specific JSON/CSV exports.
- Distinguished native-coordinate and calibrated physical-radius graphs; added coordinate scale, scale source, physical-calibration status, requested/effective radius, radius unit, and platform provenance.
- Added explicit categorical-state, binary-mask, continuous-score, and proportion/composition semantics for user-selected `adata.obs` variables.
- Added generic sparse symmetric X–Y continuous edge association.
- Added whole-slide, connected-component-aware, and user-stratified permutation scopes plus optional tissue-only restriction.
- Expanded H_expr/V_expr QC with detection, dynamic range, dominance, library-size, C/S/R correlation, smoothing-graph, and high-state diagnostics.
- Split same-spot overlap and neighboring-spot association into separate exports while retaining the combined compatibility table.
- Added optional radius/lattice/KNN graph robustness and association-direction stability exports.
- Unified GUI/Main Mapper, CLI FRAME2.6, and Spatial Graph C/S calculations through the canonical `score_adata()` engine.
- Removed duplicate H5AD loading from the Spatial Graph sample workflow.
- Replaced low-density-only graph warnings with configurable degree, isolation, component, and distance QC.
- Excluded zero-distance edges under inverse-distance weighting and recorded the exclusion count.
- Added derived-state provenance, exploratory interpretation, smoothing limitations, permutation limitations, and explicit within-table FDR scope to outputs.
- Added expression-scale-aware context detection metrics and H/V leave-one-gene-out influence QC.
- Bundled the default YAML config as a wheel package resource.
- Added `LineCollection` graph plotting with deterministic display-only edge downsampling.
- No GitHub release or public tag has been created by this stabilization work.
- Outputs remain exploratory and are not intended for diagnosis, treatment selection, or clinical decision-making.

## v0.3-beta

- Added Import / Convert workflow.
- Moved raw input conversion out of Advanced / Experimental.
- Added Raw 10x MEX/MTX → H5AD conversion.
- Added Raw Visium H5 + spatial → H5AD conversion.
- Added GEO-style duplicate-equivalent handling for uncompressed/`.gz` Visium spatial files, preferring uncompressed files with warning-level status logging.
- Added converted H5AD validation workflow.
- Kept Main Mapper centered on AnnData .h5ad input.
- Added clearer separation between file preparation, core mapping, and experimental analysis tools.
- Added strict spatial-coordinate QC with expression-only fallback and no invented spatial geometry.
- Suppressed Type A/B/C regimes, localized interface-like candidates, transition metrics, and maps when spatial QC is incomplete.
- Added optional smoothing, normalization, threshold perturbation, parameter logging, and memory preflight diagnostics with conservative defaults.
- Outputs remain exploratory and are not intended for diagnosis, treatment selection, or clinical decision-making.

## 0.2-beta — 2026-07-05

- Preserved the v0.1-beta Transition Mapper workflow, Cx/Sx definitions, defaults, and output contracts.
- Added an **Advanced Analysis** workspace with Gene Composition, Interface Enrichment, and Cx/Sx Interaction tabs.
- Added per-gene relative-contribution tables and manuscript-ready bar charts.
- Added interface/non-interface composition, fold enrichment, Hedges' g, Mann-Whitney testing, and BH-FDR.
- Added neighborhood-based coexistence, antagonism, balance, weighted spatial overlap, edge mixing, and seeded permutation inference.
- Added 300-dpi PNG, vector PDF, CSV, run-manifest, and JSON provenance outputs.
- Added a separate `advanced_cli.py` entry point; the original `app_cli.py` behavior is unchanged.
- Added an in-app Results Dashboard with a combined module/sample summary, full CSV table viewer, direct CSV/figure actions, and a one-click run-all workflow.
- Expanded Theory & Metrics with the rationale, formulas, statistical assumptions, spatial-permutation reference, and interpretation limitations for all three Advanced Analysis modules.

## 0.1-beta — 2026-07-02

- First public source release.
- Added local desktop workflows for `.h5ad` discovery, spatial scoring, map generation, interpretation, and export.
- Added local C-side and S-side gene-program optimization with a classical simulated-annealing fallback.
- Added opt-in exploratory utilities for MEX conversion, condition comparison, heuristic candidate filtering, and QUBO candidate-pool handoff.
- Added QC flags, gene-coverage reporting, coordinate fallbacks, and research-use guardrails.
- Added source installation guidance, release documentation, citation metadata, and licensing notices.
