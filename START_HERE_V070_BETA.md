# SpatialTX Studio v0.7.0-beta

Research beta candidate; not a clinical diagnostic or treatment-selection tool.

## Install and run

Extract the complete ZIP to a new folder. Do not overwrite an older installation.
Python 3.11+ is required. On a machine missing dependencies, run install_desktop.bat
(internet/package access required), then run run_desktop.bat. This is a Python
source distribution, not a standalone EXE. Existing Conda Python is preferred by
the scripts; installation affects that environment. Use an isolated environment
and `python -m pip install -r requirements-desktop.txt` if preferred.

## New diagnostic view

Comparative Analysis > Multi-Pair Pre/Post > enable Reliability Layer > run
comparison > Reliability > Detection & guidance. Select a Pre/Post row to read
its full guidance below the table. Reliability remains disabled by default.

C_zero, S_zero and both_zero are zero rates of the nonnegative program Activity
inputs, not per-gene raw-count detection rates. Their denominator is the number
of finite, nonnegative paired Activity inputs. Direction_defined uses the same
valid-input denominator. Invalid inputs are excluded, not converted to zeros.
N/A means unavailable (including older results without the added fields).

New count, fraction, basis and status columns are saved in the reliability pair
summary CSV. Existing analysis metrics and support thresholds are unchanged.
PASS does not mean biological validation or stability under count loss.

## Scope limits

No automatic sensitivity test, calibrated stability score, or new clinical cutoff
is included. Wu external-data analyses are exploratory development evidence,
not validation of the user's sample; datasets are not bundled. Explicit matrix/
scale selection remains Main Mapper-only; unsupported paths retain their guards.

Older START_HERE files describe historical builds. See release notes for current
changes and validation status. GitHub publication is a separate manual step.
