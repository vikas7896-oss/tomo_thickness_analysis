# Tomogram thickness analysis — detailed methods

## ASC dataset and algorithm

Apparent specimen thickness was estimated for all 115 tomograms using tomo_thickness v2.2, based on NumPy, SciPy and mrcfile. Denoised reconstructions were binned to 2.38 nm/voxel. A structural feature was computed as the sum of in-plane band-pass and gradient energy; no filtering was applied along Z at this feature extraction stage, so specimen surfaces were not blurred along the beam direction. The feature was averaged in Gaussian-weighted patches 150 nm wide, centred on a 50 nm grid, and the resulting depth profiles were smoothed by 5 nm along Z.

In each profile, the threshold was set at 25% of the range between the tomogram background level (5th percentile of all profile values) and the interior level of that patch (95th percentile). The specimen was taken as the strongest above-threshold interval, extended across gaps of up to 30 nm. Intervals shorter than 10 nm were ignored. Lower and upper specimen surfaces were fitted to the patch boundaries by Gaussian-weighted smoothing (100 nm scale), with iterative rejection of outliers deviating by more than 40 nm. Thickness was measured along the local surface normal.

Where the specimen extended to the edge of the reconstructed volume, values were treated as lower bounds. The thickness of each tomogram is reported as the median across the field of view, with the 10th–90th percentile range. This range describes spatial variation, not a confidence interval. All values are apparent thicknesses measured in the reconstruction and may include missing-wedge elongation along Z.

## Independent validation and selection analysis (pending numerical results)

The proposed independent check uses IMOD `findsection` (Kremer et al., 1996) to determine specimen boundaries and compares median thickness estimates between methods using correlation and mean difference. Comparison of visually excluded and retained tomograms should report group sizes, median thicknesses and interquartile ranges, Mann–Whitney U test p-value and AUC. Numerical results have not been supplied and are not reported here. The approximate 270 nm selection criterion is a guide used alongside visual assessment, not a universal physical thickness limit.

The parameter values above describe the supplied ASC study methodology; consult the script and actual run configuration for other datasets.
