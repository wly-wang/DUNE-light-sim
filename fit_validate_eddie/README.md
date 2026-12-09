# fit_validate_eddie

Merged directory combining the original `fit_eddie` and `validate_eddie` workflows.

What is shared:
- `include/functions.h` from `fit_eddie`
- one `src/main.cpp` that first performs the GH fit, then runs validation using the fitted parameters from the same executable
- one `Makefile`
- one `run.sh`

Notes:
- This merge is based on the fitter folder layout.
- Validation no longer needs hard-coded GH parameter arrays copied by hand; it consumes the fit results produced earlier in the same run.
- Build/test on Eddie is still recommended before relying on outputs.

The executable accepts an optional output directory so a new fit does not need
to overwrite an earlier result:

```bash
./run.sh /path/to/input.root /path/to/plots
```

## Dense radial fit on Eddie

After merging the supplemental radial sample with the baseline slim tree, run
the complete fit and validation as a batch job. Submit from the directory where
the scheduler output files should be written:

```bash
qsub ~/DUNE-light-sim-stand-geo/fit_validate_eddie/run_dense_radial_fit_eddie.sh \
  /home/$USER/DUNE-light-results/radial-dense-25cm-v2/combined_dense_radial.root \
  /home/$USER/DUNE-light-results/radial-dense-25cm-v2/fit
```

The result directory contains `fit_validate_dense_radial.log`, the generated
plots under `plots_hybrid_dense_radial/`, and `FIT_SUCCESS` after a clean run.

## Dense hybrid stitching scan

After producing `GH_parameters_hybrid_2set.txt`, generate fast-simulation points at
2 cm spacing from 600 cm below to 600 cm above both Z transitions with:

```bash
python3 scripts/hybrid_stitch_scan.py
```

The script compares the radial and vertical-middle parameter sets at identical
source positions and writes PDF, PNG, ROOT, CSV, and text-summary outputs under
`plots_hybrid/stitch_scan/`. For each Z boundary it produces one
radial/vertical relative-prediction plot and one absolute hybrid photon-count
plot. It also writes a diagnostic `both_models` plot that extends both the
radial and vertical parameterizations across the full scan window.

For the final result, use every unique X and Y coordinate from the validation
sample instead of the faster representative grid:

```bash
python3 scripts/hybrid_stitch_scan.py \
  --full-source-grid \
  --xy-region-plots \
  --output-dir plots_hybrid/stitch_scan_full_grid
```

`--xy-region-plots` partitions the sampled symmetry plane into nine physical
regions using three equal X intervals over 0-350 cm and three equal |Y|
intervals over 0-600 cm. It writes one low-Z and one high-Z hybrid photon plot
for every region under `plots_hybrid/stitch_scan_full_grid/xy_regions/`.

On Eddie, submit this relatively long full-grid calculation as a batch job so
it survives SSH disconnects:

```bash
qsub run_hybrid_stitch_scan_eddie.sh \
  /path/to/GH_parameters_hybrid_2set_600cm.txt \
  /path/to/source_population_debug.csv \
  /path/to/stitch_scan_full_grid
```

The job writes `hybrid_stitch_scan.log`, creates `SCAN_SUCCESS` when complete,
and also generates the 3x3 regional mismatch CSV and Markdown tables.

## Hybrid validation bias and RMS versus Z

After running `bin/FastOpticalFitValidate`, use its source-level validation CSV
to plot Bias and RMS across both stitching windows:

```bash
python3 scripts/hybrid_validation_bias_vs_z.py
```

The script uses the already-selected hybrid `total_pred` column: radial at
`Z <= 600 cm` and `Z >= 5200 cm`, and vertical in the middle. It writes low-Z
and high-Z plots for the full X/Y sample and each of the nine 3x3 X/|Y| regions
under `plots_hybrid/stitch_validation_bias_vs_z/`, together with a CSV of all
plotted numerical values.

The radial correction centers coincide with the stitch boundaries at Z = 600
and 5200 cm. In LArSoft's symmetric Z-offset convention this requires an offset
of about 2300 cm; the geometry-derived center produces the known roughly 4 cm
shift relative to these plotting coordinates.

## Detector-pair validation versus source Z

The source-level CSV sums all selected optical detectors before calculating a
residual. To retain detector-to-detector variation, build the executable and
run its validation-only mode with an extracted 14-line hybrid parameter file:

```bash
make clean && make

bin/FastOpticalFitValidate --detector-z-validation \
  /home/$USER/DUNE-light-results/radial-dense-25cm-v2/combined_dense_radial.root \
  /home/$USER/DUNE-light-results/radial-dense-25cm-v2/fit-600cm/GH_parameters_hybrid_2set_600cm.txt \
  /home/$USER/DUNE-light-results/radial-dense-25cm-v2/fit-600cm/detector_bias_vs_z
```

This mode does not refit. It uses only source-detector pairs with positive G4
truth and groups their truth-weighted residuals by the actual source Z planes.
It writes low-Z and high-Z Bias/RMS plots for all X/Y and the nine 3x3 X/|Y|
regions, plus `validation_detector_bias_rms_vs_z.csv`.

On Eddie, produce both the source-summed and detector-pair validation plots in
one batch job with:

```bash
qsub run_hybrid_validation_eddie.sh \
  /path/to/combined_dense_radial_600cm.root \
  /path/to/GH_parameters_hybrid_2set_600cm.txt \
  /path/to/source_population_debug.csv \
  /path/to/validation_vs_z
```

The two definitions are written separately under `source_bias_vs_z/` and
`detector_bias_vs_z/`. The job creates `VALIDATION_SUCCESS` only after both
complete.

To turn an existing regional stitching scan into 3x3 summary tables at the
two stitch boundaries, run:

```bash
python3 scripts/xy_stitch_mismatch_table.py \
  plots_hybrid/stitch_scan_full_grid/xy_regions/xy_region_stitch_scans.csv
```

This writes Markdown and CSV summaries beside the regional scan CSV. The
reported quantity is `100 * (N_radial / N_vertical - 1)` at the same source Z.
