# v0.7.0-beta candidate validation — 2026-10-30

## Executed

- Full unittest discovery: 320 tests passed in 121.085 seconds using the local
  Anaconda Python and a workspace-local temporary directory.
- Initial discovery found two stale 0.69 version expectations; updated those
  assertions for the beta version, then reran the complete suite successfully.
- Existing Tk teardown callbacks emitted `invalid command name ... <lambda>`
  diagnostics; unittest still completed successfully. These teardown diagnostics
  remain a test-harness limitation, not a claim of warning-free execution.
- Three public Wu H5AD samples (1160920F, CID44971, CID4535): new program-zero
  counts matched independent raw-count zero checks under raw_counts/log1p input.
  Self comparisons were used solely for UI/export QA, not Pre/Post evidence.
- CSV roundtrip preserved displayed diagnostic values. Actual Tk result loading
  created six rows; selection showed full guidance; clearing removed stale rows
  and guidance. Reliability-off/empty result handling is also covered by tests.
- Windows visual inspection confirmed the new table and selected-row guidance
  in the real-data self-check preview. This isolated panel is not a full manual
  end-to-end run. Wide tables require horizontal scrolling on smaller windows.
- No scientific formula or support threshold was changed. Detection fields are
  additive to reliability summaries, and existing regression tests passed.

## Remaining acceptance checks

- First-time dependency installation on a clean Windows machine has NOT been
  performed. Current dependencies are already installed; offline installation
  is not promised. The ZIP is Python source, not a standalone executable.
- A complete user-run six-pair workflow and all display scaling configurations
  have not been manually revalidated for this candidate.
- Current public screenshots remain historical examples. The self-check preview
  is development QA, not a screenshot of a longitudinal study or clinical result.
- External Wu validation is exploratory and does not validate a user's run.
- No release/tag/push was performed. Publish as a prerelease only after user
  acceptance; do not present this candidate as clinically validated software.

Packaging hashes and extracted-copy smoke results are recorded alongside the
ZIP in outputs, separately from this source snapshot.
