# Input selector checkpoint — 2026-10-13

Supersedes the GUI-absence note in the 2026-10-12 backend checkpoint.

Main Mapper now exposes source (X/layer), exact layer name, and declared scale
(legacy_auto/raw_counts/log1p/processed). Find shared layers reads HDF5 group
names only and lists the intersection across selected samples; it does not
load expression matrices or silently change the selected source.

The Main Mapper captures options before dispatching its worker. Parameter logs
restore source and scale after validating consistency between options and the
input-contract metadata. Existing defaults and scoring gene resolution remain.

The GUI QUBO and Advanced Analysis entry points reject nondefault source/scale.
Comparative single/multi-pair paths retain their explicit-input guard. Separate
Advanced / Experimental tools do not share this selector. The QUBO backend API
already supports explicit options, but its GUI integration is deferred until
candidate invalidation and option snapshots cover input changes consistently.

This is a source-based test ZIP, not a completed v0.69 release; application
version remains 0.68-dev. No new real-six-pair regression was run. No GitHub
mutation is included. See START_HERE_SELECTOR_TEST.md for installation and scope.

Initial full run: 314 tests, one failure in a newly added round-trip test because
JSON serializes tuples as lists. The assertion was corrected to compare JSON
representations. The revised selector suite (5 tests) and actual Tk UI suite
(4 tests) passed. Final full-suite verification is recorded separately below.

Final full suite: **315 tests passed in 106.719 seconds** in the user Python
environment. Existing AnnData index-conversion and Tk teardown warnings remain.
