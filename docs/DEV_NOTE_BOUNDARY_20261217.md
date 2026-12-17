# Beyond balance: testing an activity-weighted boundary score

17 December 2026 · SpatialTX Studio Desktop v0.7.2 · Developer note

A spot with very little immune or stromal signal can have the same balance as a spot where both programs are strong. And two adjacent spots can carry different programs even when neither contains strong signals from both. These observations led us to ask a narrower question. **If we weight changes in direction by the amount of signal on both sides, do we find more boundaries marked by tissue morphology?**

The answer depended on how many edges we selected. In eight breast cancer sections, the experimental score W found five immune infiltrate–connective tissue crossings in the top 5%, compared with three for an interface-first ranking. At 10%, the same comparison favored the original ranking, eight to six. We therefore kept W as a separate research option.

## What changes in the software

The Main Mapper uses the signed difference R = C − S. Its default C and S are means of standardized gene expression within a section. Their zero points depend on that section. A positive R alone cannot establish immune-cell abundance.

In the [YUBOISE melanoma example](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9532669), 185 of 476 spots had a positive R with zero measured C input. The review column withholds direction in those cases. All 52 original interface candidates were inside the image frame, even though 73 other spot centers fell outside it. Image bounds are a useful check, but they cannot confirm registration. We used this section for quality checks only.

Main Mapper preserves the original scores and masks. Its optional HTML view displays the actual run, including custom panels. **Tissue Review** runs a separate comparison with fixed panels, immediate neighbors and an optional W layer. The desktop viewer and [reproduction script](../benchmark_direction.py) use the [same implementation](../spatialtx_desktop/weighted_boundary.py).

## What the two rankings select

| G2 · Interface first | G2 · Experimental W |
|---|---|
| ![44 neighboring pairs selected by the interface-first ranking](screenshots/v072/G2-interface-5.webp) | ![44 neighboring pairs selected by W](screenshots/v072/G2-w-5.webp) |

Each view shows the top 5% of 867 eligible pairs across G2. The rankings share 15 of 44 selections. The turquoise lines identify selections only. The pathology comparison below restricts eligibility to specific classes before selecting pairs. [Full viewer, 10% maps and reproduction steps](screenshots/v072).

H&E and data adapted from [Alma Andersson, HER2ST, 2020](https://doi.org/10.5281/zenodo.3957257), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Images resized and overlaid by SpatialTX Studio.

## How W works

Let c and s be the nonnegative program means before per-gene centering. In this experiment they come from the default Main Mapper input transform on each raw count matrix. The separate library-size-normalized fields in Tissue Review do not enter W.

- **Activity** A = c + s describes total measured program signal.
- **Direction** D = (c − s) / (A + ε) describes relative balance when A > ε.
- **Co-activation strength** Q = 2 min(c, s) describes the amount of signal shared by the two programs at one spot.

These quantities use the existing Reliability calculations. For a directly neighboring pair i, j, we tested the following edge score with ε = 10⁻⁹.

$$
W_{ij} = |D_i-D_j| \frac{2 A_i A_j}{A_i+A_j+\varepsilon}
$$

If either direction is undefined, W is unavailable. If both directions are defined but identical, W is zero. A large directional change earns more weight when both endpoints have substantial signal. Sequencing depth, capture efficiency and differences between gene panels can affect this weighting. D does not estimate cell fractions. W does not demonstrate cell contact.

## How we compared rankings

We reused the [HER2ST study data](https://github.com/almaan/her2st/tree/85df7411b987a7dec3feff9718b869a7a82091ec/data) and the [authors’ morphology annotations](https://pmc.ncbi.nlm.nih.gov/articles/PMC8516894/). One section per patient contributed 3,481 spots in total. All RNA spots matched unique grid positions. Nine annotation rows without coordinates were omitted. This was a follow-up analysis on previously examined data. W was developed after the [initial comparison plan](../TISSUE_PROTOCOL.md).

We scored direct horizontal and vertical neighbors before joining pathology labels. For each question we retained only pairs with both ends in the specified two classes. A crossing joins different classes. An adjacent pair of labels gives a coarse boundary reference. No continuous boundary line or cell contact was measured.

For each section we selected the top 5% or 10% of eligible pairs, rounding up. The interface-first comparator prioritizes edges touching an existing candidate spot and breaks ties by absolute R change. The original software produces a spot mask, so this comparator is a research ranking derived from that mask. Undefined contrasts rank last. At a tied cutoff, each tied edge contributes in proportion to the fraction selected. Counts below pool the sections, including sections without a crossing.

| Tissue classes | Selected | Interface first | Absolute R change | Absolute D change | W |
|---|---:|---:|---:|---:|---:|
| Immune infiltrate and connective tissue, 5% | 63 | 3 | 4 | 3 | **5** |
| Same classes, 10% | 123 | **8** | 7 | 3 | 6 |
| Invasive cancer and connective tissue, 5% | 206 | **20** | 17 | 17 | 15 |
| Same classes, 10% | 406 | **31** | 25 | 27 | 29 |

There were 43 crossings among 1,192 eligible immune–connective edges. At 5%, W had 5/63 precision (7.9%) and recovered 5/43 crossings (11.6%). Three of the five hits came from section D1. There were 189 crossings among 4,026 invasive cancer–connective edges. W recovered fewer than the interface-first comparator at both cutoffs. These are conditional results within annotated regions. They do not estimate whole-slide accuracy or performance in a new cohort.

### What happens when we require a defined direction?

W was unavailable on 232 immune–connective edges and 387 invasive cancer–connective edges. Restricting all methods to the same 960 supported immune–connective edges left 42 crossings. W found five of 52 selected pairs versus four for absolute R change. At 10% both found six of 100. Reporting this denominator matters because dropping unsupported edges changes the question.

A separate exploratory model trained on other patients in the same study found 10/63 immune–connective and 10/206 invasive cancer–connective crossings at 5%. That experiment used labels for training. **Those numbers do not describe W.** The optional, packaged HER2ST coefficients use all eight patients and cannot be evaluated as held-out predictions on these sections.

## What we will test next

Our priority is to separate evidence for co-activation from evidence for a spatial transition. We would fix the eligible regions, selection fractions and assessment criteria in advance for a separate patient cohort. Matched protein measurements would help address immune–stromal proximity. A tumor-specific question needs its own anatomical reference.

[Run the comparison](../START_HERE_V072.md#reproduce-the-w-comparison) · [Pooled results](validation_072/direction_summary.csv) · [Per-section results](validation_072/direction_by_sample.csv) · [November pathology note](DEV_NOTE_PATHOLOGY_20261112.md)

Exploratory research software only. No diagnostic, prognostic or treatment-response claim is made.
