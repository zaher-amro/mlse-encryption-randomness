# mlse-encryption-randomness

Monte Carlo calibration and sensitivity scripts for MLSE-based
randomness assessment of image encryption.

This repository accompanies the manuscript "Robust Randomness
Assessment of Image Encryption Using Avalanche Effect and Modified
Local Shannon Entropy".

## Contents

- `revised_analysis.R` – complete reproducible pipeline:
  dependence audit, cross-metric calibration and evaluation,
  block-size sensitivity analysis, and the AE simulation.
- `analysis_results/` – archived outputs of the full run reported
  in the manuscript (see the table mapping below).

## Running

Full run (no environment variables needed):

    Rscript revised_analysis.R

Optional controls:

    N_CORES=4 Rscript revised_analysis.R     # parallel execution
    FAST_MODE=1 Rscript revised_analysis.R   # quick code check only
                                              # (results not for the manuscript)

Only base R is required (no external packages).

## Table mapping

| Script output | Manuscript table |
|---|---|
| table6_dependence_audit.csv | Table 6 (dependence audit) |
| table7_metric_comparison.csv | Table 7 (cross-metric comparison) |
| block_size_sensitivity.csv | Table 8 (block-size sensitivity) |
| table8_complexity.csv | Table 9 (complexity proxy) |
| table10_wall_clock_summary.csv | Table 10 (wall-clock benchmark) |
| table9_ae_validation.csv | Table 11 (AE simulation validation) |

## Archived outputs and settings

The files in `analysis_results/` are the exact outputs of the
calibration run reported in the manuscript, with **G = 2,000
calibration images** per setting and 500 independent evaluation
images per group. `analysis_metadata.txt` records the complete run
configuration, including `FAST_MODE: FALSE`, the number of cores,
and the master random seeds, so that every table can be reproduced
bit-for-bit.
