# SpatialTX Studio Desktop v0.7.2 · Research preview

This prerelease adds **Tissue Review**, including an experimental activity-weighted boundary score (W). The original Main Mapper C/S/R/G scores and candidate definitions stay in place.

- Compare W with direction change, R change and an interface-first ranking on the same section. Select the top 5% or 10% and inspect the supported edges.
- Review signal support and image bounds for each Main Mapper run. An optional offline HTML view includes the tissue image and spot barcodes. Keep sensitive exports local.
- Reproduce the HER2ST comparison with the included scripts and inspect both pooled and section-level results.

**Research finding.** Within annotated immune infiltrate and connective tissue regions, W found 5 of 63 selected pairs crossing a boundary at 5%, versus 3 for the interface-first comparator. At 10% the counts were 6 versus 8 of 123. Findings were mixed. W is experimental and has no established clinical use.

## Getting started

Download `SpatialTX_Studio_v0.7.2_preview.zip` and extract it to a new folder. Install Python 3.11 or later with Tk. On Windows run `install_desktop.bat`, then `run_desktop.bat`. The ZIP contains Python source, launchers and documentation. The application displays `0.7.2-preview`. The matching SHA-256 checksum is attached.

[Installation and examples](https://github.com/parkhyokhan-MD/spatialtx-studio/blob/v0.7.2/START_HERE_V072.md) · [Developer note](https://github.com/parkhyokhan-MD/spatialtx-studio/blob/v0.7.2/docs/DEV_NOTE_BOUNDARY_20261217.md) · [한국어 사용 안내](https://github.com/parkhyokhan-MD/spatialtx-studio/blob/v0.7.2/START_HERE_TISSUE.md)

The program requires local H5AD inputs. Original research datasets and patient images are excluded from the distribution.
