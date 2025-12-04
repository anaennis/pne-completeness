# PNe Completeness Analysis Pipeline

If using this code, please cite Ennis et al. 2025 (doi:10.48550/arXiv.2511.11479)

## Overview

This pipeline calculates the completeness fraction (recovery rate) for the detected Planetary Nebula (PNe) population in a given MUSE data cube. The process involves generating synthetic PNe, injecting them into a target image, running a detection routine on the synthetic image, and comparing the recovered sources to the input list.

The pipeline includes:
- **Helper modules**: `compsrc_helpers.py`, `comp_bins.py` (Python utilities)
- **Interactive notebooks**: Jupyter notebooks for visualization, quality control, and manual tuning
- **External tools**: SExtractor for source detection, DAOphot for photometry

## Dependencies

- Python 3.x
- numpy, scipy, matplotlib, pandas
- astropy (FITS, WCS, coordinates, tables)
- photutils (aperture photometry)
- shapely, skimage
- idlwrap

## Pipeline Workflow

### Step 0 (Optional): Image Preparation

Choose the appropriate notebook based on your image type:

**For mosaics**: `stitch.ipynb`
- Use when working with multiple images that need to be combined into a single mosaic
- Stitches together multiple FITS images into a unified reference image

**For edge issues**: `padding.ipynb`
- Use when synthetic sources fall outside the image boundaries due to rotation or irregular image shapes
- Adds 2-pixel NaN-filled borders on all sides of the image to prevent edge effects
- Ensures generated sources near edges remain within the padded image footprint

### Step 1: Generate Synthetic Sources
**Notebook**: `comp_gensrc_big.ipynb`

- Loads FITS image and observed PNe catalog
- Generates synthetic PNe following the Planetary Nebula Luminosity Function (PNLF; Ciardullo 1989)
- Samples positions within survey footprint using Monte Carlo
- Injects synthetic sources into image using photutils
- Creates diagnostic plots (PNLF, spatial distribution, synthetic image)

**Key outputs**:
- Synthetic source catalogs: `completeness/cat_{i}.dat` (x, y, mag)
- Modified FITS images with injected sources

**Important**: Review PNLF histograms and spatial distribution plots to verify synthetic sources are realistic before proceeding.

### Step 2: Source Detection & Matching
**Notebook**: `compl_match.ipynb`

- Runs SExtractor on synthetic images to detect sources
- Cross-matches detected sources with input catalog using sky coordinates
- Applies quality cuts (distance from galaxy center, magnitude limits)
- Validates matching with diagnostic plots

**Key outputs**:
- SExtractor catalogs: `completeness/sexotp_{i}.cat`
- Matched catalogs: `completeness/match{i}.cat` (x, y, mag_aper, mag)

**Important**: Check spatial distribution plots to ensure matching is clean and no real PNe contaminate the simulated sample.

### Step 3: Completeness Calculation
**Notebook**: `completeness_genbin.ipynb`

**Workflow**:

1. **Setup**: Load observed PNe catalog, FITS image, define radial bins (default: 18 equal-number bins)

2. **Area calculation**: Monte Carlo sampling to determine effective survey area per radial bin

3. **Individual slice inspection** (Run this first!):
   - Set slice number (e.g., `i = 12`)
   - Load SExtractor output, simulated input, and matched catalogs
   - Apply selection cuts (mag > 20, r > 60 px from center)
   - Remove real PNe from simulated catalog (1 arcsec matching)
   - Compute spatial completeness (by radial bin)
   - Compute photometric completeness (by magnitude bin)
   - **Review diagnostic plots** to verify bins and completeness values are reasonable

4. **Batch processing** (Only after verification!):
   - Loop over all slices (1–19)
   - Compute completeness for each slice
   - Save results to files

**Key outputs** (per slice `i`):
- `completeness/res_sp{i}` — Spatial completeness (r_major, area_per_bin, completeness)
- `completeness/res_mg{i}` — Photometric completeness (magnitude, detection_completeness, counts_simulated)

**Important**: 
- Always run the individual slice section first to visually inspect results
- Only run batch processing after confirming completeness values look correct
- Check that spatial completeness doesn't drop unexpectedly at any radius
- Verify photometric completeness declines smoothly with magnitude

### Step 4: Aggregate Results & Visualization
**Notebook**: `comp_graph.ipynb`

- Loads completeness results from all slices (1–19)
- Plots individual slice completeness to check consistency
- Computes mean completeness per bin (averaged across all slices)
- Handles edge cases (NaN, inf, values >1.0)
- Generates final completeness curves

**Key outputs**:
- `compl_mag` — Averaged photometric completeness (magnitude, completeness)
- `compl_sp` — Averaged spatial completeness (r_major, completeness, area_per_bin)
- `comp_rmajor.png` — Spatial completeness plot
- `comp-mag.png` — Photometric completeness plot

**Important**: Review plots to ensure:
- Spatial completeness is consistent across slices (no outliers)
- Photometric completeness shows expected decline with faint magnitudes
- No unphysical jumps or discontinuities in averaged curves

## Quick Start

```bash
# 1. Generate synthetic sources (creates ~20 slices)
jupyter notebook comp_gensrc_big.ipynb
# Review PNLF and spatial plots before continuing

# 2. Run SExtractor and match catalogs
jupyter notebook compl_match.ipynb
# Verify matching quality with diagnostic plots

# 3. Calculate completeness
jupyter notebook completeness_genbin.ipynb
# IMPORTANT: Run individual slice section first (i=12)
# Check bins and completeness values look reasonable
# Only then run batch processing loop

# 4. Aggregate and visualize final results
jupyter notebook comp_graph.ipynb
# Review averaged completeness curves
```

## Output Summary

Final completeness corrections for PNLF analysis:
- **Spatial**: Apply `compl_sp` to correct PNe counts per radial bin
- **Photometric**: Apply `compl_mag` to correct for incompleteness at faint magnitudes

These tables account for detection incompleteness and enable robust estimation of the true PNe luminosity function.
