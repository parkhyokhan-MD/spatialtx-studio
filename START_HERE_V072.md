# SpatialTX Studio Desktop v0.7.2 · Research preview

[한국어 안내](START_HERE_TISSUE.md) · [Developer note and results](docs/DEV_NOTE_BOUNDARY_20261217.md)

## Install and launch

Extract the source ZIP to a new, short path. Keep previous installations separate. Python 3.11 or later with Tk and access to a Python package index are required. On Windows run `install_desktop.bat` and then `run_desktop.bat`. The ZIP contains Python source and launchers.

For a dedicated Python environment, activate it and run these commands from the extracted folder.

```sh
python -m pip install -r requirements-desktop.txt
python desktop_app.py
```

## Try the experimental W score

1. Choose **Tissue Review · W** at the top of the desktop application. Choose a single-section H5AD file and a new output location.
2. Select standard Visium for a hexagonal spot lattice or square for a square grid such as HER2ST. The W comparison requires neither the epithelial option nor the HER2ST model.
3. Run the analysis. In the local HTML viewer select **W · 활동량 가중 경계 / Experimental**. Compare the same section with **|ΔD|**, **기존 R 차이** (absolute R change) or **기존 후보 우선 순위** (interface first). Change the selection to 5% or 10%. **Common support** compares only edges with defined W. The viewer displays positive scores and breaks ties by input order. It ranks the full eligible tissue, while the research tables restrict ranking to annotated regions and average ties.
4. Examine `spots.csv` for A, D and Q, `edges.csv` for W and the baseline rankings, and `qc.json` for defined and unavailable counts. Missing W is distinct from a zero contrast. W uses the pre-centering means of the default Main Mapper panels. It is sensitive to measurement depth.

The command line produces the same offline review.

```sh
python -m spatialtx_desktop.tissue_cli sample.h5ad results --platform visium
python -m spatialtx_desktop.tissue_cli breast.h5ad results --platform square
```

Use raw nonnegative integer counts in X, unique spot barcodes and human gene symbols, integer `obs.array_row` and `obs.array_col`, and full-resolution pixel x,y in `obsm["spatial"]`. Use 0/1 for optional `obs.in_tissue`. Images use the corresponding hires or lowres scale in `uns["spatial"][library]["scalefactors"]`. Without an image the viewer shows coordinates only. Confirm orientation and registration independently. Standard Visium HD bins and irregular single-cell coordinates have not been validated in this view.

The optional epithelial panel is a proxy. The optional HER2ST reference is for exploratory square-grid breast tissue comparisons only. Its included coefficients were fitted to all eight sections. Do not treat predictions on training sections as independent validation.

## Review an actual Main Mapper run

Select **조직 대조 HTML 저장** before scoring. In **Interpretation**, select a sample and click **조직 대조 열기**. The overlay uses that run's input, genes and settings. The original C/S/R/G scores, thresholds and candidate assignments are preserved. The separate `R_review` field withholds direction when the dominant side lacks signal, both inputs are zero, the input scale is uninterpretable, or the position is outside the available frame or marked off tissue. Auto-detected scales are provisional.

**Privacy.** HTML review files may contain images and barcodes. Treat all exports as potentially sensitive. Main Mapper HTML is off by default. The separate Tissue Review tool writes a self-contained HTML view.

## Reproduce the W comparison

Use the [HER2ST data revision](https://github.com/almaan/her2st/tree/85df7411b987a7dec3feff9718b869a7a82091ec/data) for A1, B1, C1, D1, E1, F1, G2 and H1. Place each section's files in one directory named `her2_data`. For each ID copy the following files.

- `ST-cnts/ID.tsv.gz`
- `ST-spotfiles/ID_selection.tsv`
- `ST-pat/lbl/ID_labeled_coordinates.tsv`
- The H&E JPEG under `ST-imgs/<patient>/ID/`, renamed to `ID.jpg`

```sh
python benchmark_direction.py --raw her2_data w_results
```

Compare the two CSVs with [the published tables](docs/validation_072). The endpoint codes CS and ES refer to immune infiltrate or invasive cancer paired with connective tissue. N counts pairs, P counts reference crossings, K counts selected pairs and TP counts selected crossings. The common subset requires defined direction on both sides. The separate held-out model experiment can be run with `python benchmark_heldout.py her2_data model_results`. For the full software test suite, also install the dependencies in `requirements.txt` and pytest.

Research use only. Inspect the limitations in the developer note before interpreting rankings.
