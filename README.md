# cropland-carbon-repo-public
Custom Python scripts for paper *Global Aboveground Biomass Loss from Tree Cover to Cropland Conversion in the 21st Century* by Wee et al.  
Corresponding authors: Shi Jun Wee (sjwee@umd.edu), Xiao-Peng Song (xpsong@umd.edu), Dept of Geographical Sciences, University of Maryland

The scripts include functions to implement space-for-time substitution to estimate aboveground biomass (AGB) loss from tree cover-to-cropland conversion (T2C)  

## Repository Contents
* **`cropcarbon_algorith_v08_1.py`** — Core space-for-time substitution algorithm (`gedi_matching_2`, `carbon_estimate_2`, and `carbon_estimate_2_intermediate`) matching tree-to-cropland (T2C) pixels to nearby GEDI footprints across 0.05° (~5 km) grid cells within 10° × 10° tiles.
* **`error_propagation.py`** — Propagates GEDI biomass prediction uncertainty and activity-data uncertainty across epochs.

*(Note: Routine geospatial preprocessing—spatial tiling, raster alignment, and generation of T2C conversion masks from public UMD GLAD and cropland datasets—was performed prior to executing these analysis scripts.)*

---

## System Requirements
* **Custom code dependencies:** Python ≥ 3.9 with the following packages:
  * `numpy` (≥ 1.26)
  * `geopandas` (≥ 0.14)
  * `rasterio` (≥ 1.3)
  * `shapely` (≥ 2.0)
* **Non-standard hardware:** None required for single-tile execution on a standard desktop/laptop (`n_processes=1`). Global batch processing across all 10° × 10° tiles uses Python `multiprocessing` (default `n_processes=40–60` on multi-core workstations/HPC nodes; adjust `n_processes` to match available CPU cores).

---

**Clone this repository here:** https://github.com/sjwee-geo/cropland-carbon-repo-public
