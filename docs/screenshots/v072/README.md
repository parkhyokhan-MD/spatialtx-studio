# Tissue Review · HER2ST G2

These figures come from [SpatialTX Studio v0.7.2](https://github.com/parkhyokhan-MD/spatialtx-studio/releases/tag/v0.7.2), with a square grid and default panels. Each turquoise segment joins one selected pair of adjacent spots. Switching layers leaves the tissue coordinates unchanged.

| H&E in the viewer | Interface first · top 5% | Experimental W · top 5% |
|---|---|---|
| ![G2 H&E](G2-he.webp) | ![Interface-first selection of 44 pairs](G2-interface-5.webp) | ![W selection of 44 pairs](G2-w-5.webp) |

The section has 467 spots and 867 eligible neighboring pairs. Both rankings use this full set as the denominator. W is undefined for 11 pairs. At the 5% cutoff, each ranking selects 44 pairs and 15 appear in both. At 10%, the [interface-first](G2-interface-10.webp) and [W](G2-w-10.webp) rankings each select 87 pairs, with 21 in common.

**Overlap measures agreement between the rankings.** These images do not label true boundaries. The [pathology comparison](../../DEV_NOTE_BOUNDARY_20261217.md) uses a different denominator because it restricts each evaluation to two annotated classes. On G2 alone, among 146 immune infiltrate and connective tissue pairs, the top eight included two annotated crossings for interface first and one for W. See the [section-level table](../../validation_072/direction_by_sample.csv).

## Offline viewer

![SpatialTX Studio v0.7.2 Tissue Review showing G2 with W at 5%](G2-tissue-review.png)

## Reproduce these views

Use the G2 files described in the [reproduction guide](../../../START_HERE_V072.md#reproduce-the-w-comparison). Run the following from the v0.7.2 project root with a fresh output directory.

```python
from pathlib import Path
from benchmark_her2 import read_sample
from spatialtx_desktop.tissue_review import review, export_review

result = review(read_sample(Path("her2_data"), "G2"), "square")
export_review(result, Path("review_G2"), "G2")
edges = result[1].query("eligible")
for k in (44, 87):
    original = set(edges.nlargest(k, "legacy_first").index)
    weighted = set(edges.nlargest(k, "W").index)
    print(k, len(original & weighted))
```

Open `review_G2/review.html`. Choose the original image, interface-first ranking or W layer. Leave Common support off, opacity at 90% and the full section in view. The WebP files are direct exports of the viewer canvas at 1702 × 1800. The PNG shows the browser view. The images were downsampled for display by the analysis software, overlaid where indicated and encoded for web use. No labels, barcodes or patient records are needed in the published figures.

## Image and data credit

Alma Andersson, [Spatial Deconvolution of HER2-positive Breast Tumors Reveals Novel Intercellular Relationships | Data](https://doi.org/10.5281/zenodo.3957257), Zenodo, 2020. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). [Source section G2](https://github.com/almaan/her2st/tree/85df7411b987a7dec3feff9718b869a7a82091ec/data/ST-imgs/G/G2). SpatialTX Studio produced the viewer and overlays. The original data and histology retain their own license.
