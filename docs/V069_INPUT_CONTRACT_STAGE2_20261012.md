# v0.69 input contract — core/QUBO backend checkpoint

Development continues from the user's extracted September 28 stage-1 test build.
The source was copied into the new workspace without desktop_results, caches, raw
H5AD or Git metadata. No published archive, tag or remote repository was modified.

## Available to Python callers

`ScoringOptions(input_layer=None, input_scale="legacy_auto")` preserves the old
X/max>20/nonnegative log1p heuristic. Optional input_layer selects an exact layer
name; missing layers fail instead of falling back to X.

- raw_counts: finite, nonnegative, integer-like input required; log1p once.
- log1p: finite nonnegative, user-declared already transformed; no further log.
- processed: finite values, including signed values, passed through. This does
  not make negative Activity valid; existing Reliability domain rules remain.
- legacy_auto: historical heuristic and behavior retained.

No library-size normalization, clipping, imputation or gene aggregation is added.
Only selected C/S or QUBO candidate columns are densified. Source AnnData is not
modified. Layer validation inspects sparse stored values without densifying X.

Core score_adata/score_h5ad and single-/multi-seed QUBO accept the same options.
Candidate variance discovery, objective construction and before/after scoring use
the selected source consistently. Explicit metadata identifies the layer and scale.

## Deliberately not exposed in the GUI yet

H/V, comparative normalization, technical-QC, graph and advanced-analysis input
paths still need coordinated integration. ComparativeConfig rejects non-default
input settings to prevent mixed-domain C/S and H/V results. The Main Mapper GUI
preset importer likewise rejects these backend-only explicit options for now.
There is no new dropdown pretending to control all those paths.

Remaining work before an interactive stage-2 build:

1. Wire H/V expression and detection provenance to the selected source; preserve
   legacy raw-layer detection as an explicitly distinguishable old policy.
2. Update comparative QC and cache identity/metadata consistently.
3. Pass settings through graph, advanced-analysis and GUI QUBO callbacks.
4. Bind UI source/scale controls and preset restore only after path integration.
5. Run real six-pair legacy and explicit-source regression before packaging.

New tests cover small raw counts, already logged high values, layer isolation,
dense/sparse equality, missing layers, negative/noninteger/nonfinite inputs,
legacy thresholds, guarded comparative integration, and single-/multi-seed QUBO
equivalence between a selected layer and the same matrix in X.

## Verification checkpoint

The unrestricted user-environment full suite passed: 309 tests, 117.191 seconds.
After a direct comparative-API guard was added, the complete explicit-input module
passed all 12 tests (including one additional test absent from the full-suite run).
Thus 310 distinct tests passed across the runs, not a claimed single 310-test run.
The sandbox full run initially encountered temp-directory permission failures;
the subsequent sandbox workspace-temp run stalled and was interrupted. Neither
failed/stalled run is counted as a pass. AnnData/Tk warnings remain in full logs.
No new real-six-pair run or new ZIP was produced for this backend checkpoint.
