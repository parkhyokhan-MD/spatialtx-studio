# Developer note: How does the SpatialTX interface line up with tissue pathology?

November 12, 2026 · Research update after [v0.7.0-beta](https://github.com/parkhyokhan-MD/spatialtx-studio/tree/v0.7.0-beta). No software or scoring changes.

We wanted to know whether the zones highlighted by SpatialTX fall on boundaries that can be seen in tissue. The current interface mask combines high immune-program and stromal-program scores (C and S) with a high local change in their balance (G). We kept that definition fixed and used existing tissue annotations, rather than drawing boundaries around the RNA results.

**What we tried.** Early comparisons with [oral cancer spot labels](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE208253) and [colorectal cancer annotations](https://zenodo.org/records/7760264) did not show a consistent advantage for adding G when the number of selected spots was held fixed. We also tried a different question using [same-section RNA and protein data](https://zenodo.org/records/18379156): do RNA-selected zones preferentially contain CD8 T cells close to stromal cells? Few fields had enough eligible regions for a comparison, and those comparisons were mixed. Cell proximity is not the same as cell contact or a histological boundary.

**What we found in bladder tissue.** We checked image and spot alignment in [B10](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8171242) and [B15](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8171246) and used shared borders from the [released QuPath annotations](https://zenodo.org/records/16856762). These are borders between tumor-rich and tumor-associated stroma-rich regions, not between pure tumor and normal stroma. At the same number of selected spots, G did not improve separation of spots near the border from spots in the stroma interior in either section.

We then tried prioritizing neighboring spots where only C was high on one side and only S was high on the other. Selecting the top 5% of edges in each section gave:

| Section | Edges selected | Crossings found: balance-change ranking | Crossings found: interface-first ranking |
|---|---:|---:|---:|
| B10 | 1,137 | 53 → 59 (of 893) | 46 → 61 (of 893) |
| B15 | 1,558 | 94 → 102 (of 1,126) | 141 → 134 (of 1,126) |

Arrows show counts before → after prioritizing the neighbor contrast. The interface-first baseline is a research-only edge ranking: it prioritizes edges touching a spot selected by the existing interface mask. These are descriptive counts from two sections, not whole-slide accuracy estimates. Edges outside the evaluated regions were not treated as negatives.

**What this changes for us.** The interface is still an RNA-defined candidate zone, not a validated tumor–stroma boundary detector. Neighbor contrast is worth testing, but not ready to add to the scoring rules. Next we will keep the formula fixed and define the reference before looking at the RNA maps: a morphology-based boundary for the anatomical question, and a matched protein-based reference for the immune–stromal question. Neither analysis establishes treatment response or clinical utility.
