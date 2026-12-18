# tomo_thickness_analysis

Quantitative estimate of apparent specimen (ice) thickness from reconstructed cryo-electron tomograms, with per-tomogram QC figures, manuscript-ready dataset figures, and an optional cross-check against IMOD `findsection`.

It was written to justify, with numbers, which tomograms of a dataset were excluded after visual inspection. The data were in-vitro ASC speck tomograms, where ice thickness varies across the field of view and is usually greatest in the shadow of the speck. It works on any set of reconstructions (raw or denoised) in MRC format.

## Method in brief

For each tomogram:

1. **Binning.** The volume is block-averaged to about 2.5 nm/voxel (`ANALYSIS_PIXEL_NM`) and is never upsampled.
2. **Structure feature.** At every voxel, in-plane (XY) band-pass energy and XY gradient energy are computed, each normalised to its mean, and summed. Nothing is filtered along Z, so the specimen surfaces are not blurred further along the beam direction.
3. **Z profiles.** The feature is averaged in Gaussian-weighted XY patches (150 nm wide, on a 50 nm grid), giving one Z profile per patch, smoothed by 5 nm along Z.
4. **Boundaries.**
   - The background level is the 5th percentile of all profile values in the tomogram.
   - Each patch has its own threshold: background + `BOUNDARY_FRACTION` × (that patch's 95th-percentile level − background).
   - Above-threshold runs shorter than `MIN_RUN_NM` are discarded.
   - The specimen is the strongest run plus any neighbouring runs separated from it by gaps of at most `MAX_GAP_NM`. This keeps faint texture in empty ice or vacuum from being counted.
   - Boundaries are located to sub-voxel precision by linear interpolation at the threshold crossings.
5. **Censoring.** If material reaches the top or bottom of the reconstructed box, that side is flagged, and the thickness there is reported as a lower bound rather than discarded.
6. **Surfaces.** Smooth lower and upper surfaces are fitted to the patch boundaries by Gaussian-weighted normalised convolution (scale 100 nm) with iterative rejection of outliers (> 40 nm). Thickness is reported both along Z and along the local surface normal, which corrects for slab tilt.
7. **findsection cross-check (optional).** IMOD `findsection` runs on the original volume. Its surface model is converted with `model2point`, and the two methods are compared patch by patch and per tomogram (Pearson r and Bland–Altman).

Thickness is **apparent**: it is measured in the reconstruction and so includes the missing-wedge elongation along Z.

## Requirements

- Python ≥ 3.9 with `numpy`, `scipy`, `mrcfile`, `matplotlib`, and optionally `openpyxl` for the Excel workbook (`pip install -r requirements.txt`).
- Optional: IMOD (`findsection`, `model2point` on `PATH`) for the cross-check. Without it the script runs normally and skips that comparison.

## Usage

All paths and parameters are set in the `CONFIG` block at the top of the script. There are no command-line arguments.

```bash
# edit INPUT_DIR / OUTPUT_DIR (and any parameters) in the script, then
python tomo_thickness_v2_2.py
```

- `INPUT_DIR` is searched recursively for `.mrc`, `.rec` and `.map` files.
- Tomograms are processed in parallel (`NUM_WORKERS`).
- Results are cached per tomogram. With `RESUME = True`, re-runs skip tomograms whose file and analysis parameters are unchanged.
- `DATASET_FIGURES_ONLY = True` rebuilds only the dataset figures and tables from the cached results, which takes seconds.
- `VISUAL_REMOVED_LIST` (optional) is a text file with one tomogram name per line, listing those excluded by eye. It enables the kept-vs-removed comparison: Mann–Whitney test, AUC, and a descriptive, post hoc Youden threshold.

### Choosing the boundary threshold

Each tomogram gets a `tuning_boundary_fraction.png`, which shows its central XZ slice with the boundaries drawn at several values of `BOUNDARY_FRACTION`. Choose the value on a few tomograms checked by eye (e.g. in 3dmod), then run the whole dataset with that one fixed setting.

## Outputs

`OUTPUT_DIR/`

| File | Content |
|---|---|
| `thickness_summary.csv` | One row per tomogram: median, mean, p10–p95, central-region median, % area above thresholds, coverage, lower-bound flag, findsection agreement |
| `dataset_stats.json` | Dataset summary, findsection agreement, kept-vs-removed statistics |
| `dataset_figures/ranked_thickness`, `ranked_thickness_named` | Per-tomogram median thickness (10th–90th percentile bars), ranked; the `_named` version labels each tomogram |
| `dataset_figures/histogram`, `histogram_bin_labels` | Distribution of per-tomogram thickness; the `_bin_labels` version numbers each bar |
| `dataset_figures/figure_data_workbook.xlsx` (+ CSVs) | Tomogram name, rank and histogram bin for every point and bar in the figures |
| `dataset_figures/findsection_agreement`, `kept_vs_removed`, `xz_gallery` | Method comparison, visual-exclusion comparison, XZ gallery from thinnest to thickest |
| `per_tomogram/<name>/` | `qc.png` montage; `panels/` (each panel as PNG at `FIG_DPI` and as PDF); `tuning_boundary_fraction.png`; MRC maps (`thickness_nm`, `thickness_along_z_nm`, `lower_surface_z_nm`, `upper_surface_z_nm`, a 3D slab mask, `central_xz`); `patches.csv`; findsection log and models |

Dataset figures are written as PNG and PDF (editable text); formats and DPI are set by `FIG_FORMATS` / `FIG_DPI`.

## Parameters

Every parameter is documented at the end of the script: its purpose, typical range, and the effect of raising or lowering it. The ones that matter most for absolute thickness are `BOUNDARY_FRACTION`, `MAX_GAP_NM`, `BACKGROUND_PERCENTILE` and `MIN_RUN_NM`. Report the values used. They shift absolute thickness more than they change the ranking of tomograms.

## Citation

If you use the findsection comparison, please cite IMOD: Kremer, J.R., Mastronarde, D.N. & McIntosh, J.R. (1996) Computer visualization of three-dimensional image data using IMOD. *J. Struct. Biol.* 116, 71–76.
