# SpatialTX Studio Desktop v0.7.2

Version 0.7.2 adds **Tissue Review**, including an experimental activity-weighted boundary score (W). The original Main Mapper C/S/R/G scores and candidate definitions stay in place.

- Compare W with direction change, R change and an interface-first ranking on the same section. Select the top 5% or 10% and inspect the supported edges.
- Review signal support and image bounds for each Main Mapper run. An optional offline HTML view includes the tissue image and spot barcodes. Keep sensitive exports local.
- Reproduce the HER2ST comparison with the included scripts and inspect both pooled and section-level results.

**Research finding.** Within annotated immune infiltrate and connective tissue regions, W found 5 of 63 selected pairs crossing a boundary at 5%, versus 3 for the interface-first comparator. At 10% the counts were 6 versus 8 of 123. Findings were mixed. W is experimental and has no established clinical use.

## See the software in use

[Compare both rankings on G2](https://spatialtx-studio-research.parkhyokhan.chatgpt.site/#tissue-comparison) · [Screenshots, credits and reproduction steps](https://github.com/parkhyokhan-MD/spatialtx-studio/tree/v0.7.2/docs/screenshots/v072)

![Tissue Review showing W on HER2ST G2](https://raw.githubusercontent.com/parkhyokhan-MD/spatialtx-studio/v0.7.2/docs/screenshots/v072/G2-tissue-review.png)

H&E adapted from [Alma Andersson, HER2ST](https://doi.org/10.5281/zenodo.3957257), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). SpatialTX Studio resized the image and added the W overlay.

## Getting started

[Download SpatialTX Studio v0.7.2 (ZIP)](https://github.com/parkhyokhan-MD/spatialtx-studio/releases/download/v0.7.2/SpatialTX_Studio_v0.7.2.zip) and extract it to a new folder. Install Python 3.11 or later with Tk. On Windows run `install_desktop.bat`, then `run_desktop.bat`. The ZIP contains Python source, launchers and documentation. The application displays `0.7.2`. The matching SHA-256 checksum is attached.

[Installation and examples](https://github.com/parkhyokhan-MD/spatialtx-studio/blob/v0.7.2/START_HERE_V072.md) · [Developer note](https://github.com/parkhyokhan-MD/spatialtx-studio/blob/v0.7.2/docs/DEV_NOTE_BOUNDARY_20261217.md) · [한국어 사용 안내](https://github.com/parkhyokhan-MD/spatialtx-studio/blob/v0.7.2/START_HERE_TISSUE.md)

The program requires local H5AD inputs. Original research datasets and patient images are excluded from the distribution.
