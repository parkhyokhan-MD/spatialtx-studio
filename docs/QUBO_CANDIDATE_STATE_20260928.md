# QUBO candidate lifecycle follow-up (2026-09-28)

Local follow-up to v0.68-beta; published ZIP, tag and scientific calculations are unchanged.

## Problem

C and S optimizations exclude the opposite program as it exists at run start.
Two separately calculated pending candidates can overlap after the first is applied.
The overlap guard correctly blocked application, but its selection-logic error
message did not explain that the opposite program had changed.

## Fix

- Attach an immutable normalized opposite-program snapshot to both single-seed
  and multi-seed completion messages, captured before background execution.
- Check pending candidates in the existing UI message poll and immediately before
  Apply. Clear outdated candidates and disable Apply with explicit rerun guidance.
- Applying another candidate or restoring fixed genes also checks pending results.
- Compare normalized gene sets; case, whitespace and order alone are not changes.
- Missing provenance is treated as outdated. Original C/S overlap validation stays.
- Candidate display text is retained for inspection; status marks it outdated.

Only one side may be optimized. For both sides, optimize C, apply C, then optimize
S and apply S (or the reverse). Candidates are never silently trimmed, reassigned,
or recalculated. Recompute maps explicitly after applying the desired programs.

## Scope

This patch tracks opposite-program changes, not a complete provenance contract for
sample, optimizer settings or candidate-pool changes. No score, optimizer objective,
gene matching rule or published release asset is changed.

## Regression coverage

`tests/test_qubo_candidate_state.py` covers single-side and reverse-order usage,
manual edits, normalization equivalence, missing snapshots, rerun after Apply,
fixed restoration, unchanged overlap rejection, delayed results in both optimizer
modes, and periodic invalidation. UI handlers are exercised with lightweight fake
widgets; existing desktop tests exercise real Tk initialization.

Validation on 2026-09-28: all 286 tests passed (276 existing + 10 new),
114.582 seconds, using Anaconda Python with `-X utf8 -B -m unittest discover
-s tests -q`. Existing AnnData index and Tk after-callback teardown warnings
were observed without test failures. `git diff --check` passed. The six-pair
scientific workflow was not rerun for this UI-only patch; previous release
validation must not be interpreted as a new real-data run for this change.
