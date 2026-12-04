# cropland-carbon-repo-public
Custom Python scripts for paper *Global Aboveground Biomass Loss from Tree Cover to Cropland Conversion in the 21st Century* by Wee et al.  

Corresponding authors:  
* Shi Jun Wee (sjwee@umd.edu), Dept of Geographical Sciences, University of Maryland
* Xiao-Peng Song (xpsong@umd.edu), Dept of Geographical Sciences, University of Maryland

## Repository Contents
* **`cropcarbon_algorithn_v08_1.py`** — Core space-for-time substitution algorithm matching tree-to-cropland (T2C) pixels to nearby GEDI footprints across 0.05° (~5 km) grid cells within 10° × 10° tiles.
* **`cropcarbon_errorProp.py`** — Based on cropcarbon_algorithm_v08_1.py; takes in 100 resampled AGBD estimates per footprint while resampling footprints with replacement in each iteration (i.e., two-staged nested bootstrap resampling) to account for (1) uncertainty in the L4A AGBD models and (2) uneven distribution of GEDI footprints at forests along agricultural frontiers.
* **`EqualProbabilitySampling.ipynb`** — Area estimators to quantify T2C area and its uncertainty, based on Tyukavina et al. (2025) (see https://doi.org/10.1016/j.rse.2025.114714).

*(Note: Routine geospatial preprocessing, including spatial tiling, raster alignment, generation of T2C conversion masks from public UMD GLAD datasets, and GEDI filtering + resampling 100 AGBD predictions, was performed prior to executing these analysis scripts.)*

## System Requirements
* **Dependencies for custom code:** Python ≥ 3.10 with the following packages:
  * `numpy` (≥ 2.2)
  * `geopandas` (≥ 1.1)
  * `rasterio` (≥ 1.4)
  * `shapely` (≥ 2.1)
  * `pyogrio` (≥ 0.11)
  * `pandas` (≥ 2.3)
  * bash code to install these dependencies: `pip install numpy geopandas rasterio shapely pyogrio pandas` *(typically takes up to 5mins to install on a desktop computer)*
* **Non-standard hardware:** None required for single-tile execution on a standard desktop/laptop (`n_processes=1`). Global batch processing across all 10° × 10° tiles uses Python `multiprocessing` (default `n_processes=40–60` on multi-core workstations/HPC nodes; adjust `n_processes` to match available CPU cores).

## Instructions for running Demo data
1. *Clone this repository here:* https://github.com/sjwee-geo/cropland-carbon-repo-public.
2. Download the demo data^ here: https://drive.google.com/drive/folders/1Wu98LswCTtdQ5PO8ppt6PGDAhD8ng2va?usp=drive_link
3. Change all input file paths in the following scripts at lines with `### CHANGE PATH ACCORDINGLY`: **`cropcarbon_algorithn_v08_1.py`**, **`cropcarbon_errorProp.py`**, **`EqualProbabilitySampling.ipynb`**.
4. Comment/uncomment the relevant lines in **`cropcarbon_algorithn_v08_1.py`** and **`cropcarbon_errorProp.py`** if multiprocessing or using a single process. Search the relevant chunk using the `multiprocessing` as a keyword.
5. Required inputs and expected outputs are listed at the top of each script; refer accordingly.

Estimated compute time for demo code:
- Execute **`cropcarbon_algorithn_v08_1.py`** and **`cropcarbon_errorProp.py`** on a typical desktop w/o multiprocessing: Up to 1h  
- Execute **`EqualProbabilitySampling.ipynb`**: instantaneous

^Description of each demo file:
1. **`GEDI_L4A_10S_040W.gpkg`**: GEDI footprints concatenated to 10x10 deg tile, with only one AGBD estimate per footprint directly obtained from the GEDI L4A product w/o modifications
2. **`GEDI_L4A_10S_040W_T2C.gpkg`**: Same as above, but filtered to areas in the vicinity of T2C pixels only, to reduce file size
3. **`GEDI_L4A_10S_040W_(0-3).gpkg`**: Each of the four files contain GEDI footprints each with 25 resampled AGBD prediction (25x4=100 in total), also filtered to T2C areas only
4. **`Grid_5km_10S_040W.gpkg`**: Processing grids for space-for-time substitution at 0.05x0.05 degree resolution (10x10 degree tile)
5. **`Mask_FC_10S_040W.tif`**: Binary T2C mask derived from UMD GLAD cropland, tree cover loss, and tree height maps, for the 2020-2023 epoch (10x10 degree tile)
6. **`Treecover2000_ext_10S_040W.tif`**: Tree canopy cover in % for the year 2000, from UMD GLAD (10x10 degree tile)
7. **`Treeheight_ext_2000_10S_040W.tif`**: Tree height data in meters for the year 2000, from UMD GLAD (10x10 degree tile)
8. **`reference_sample_data_v07-2.xlsx`**: Sample interpretation results, to compute T2C area estimates and uncertainty
9. **`strata_info.xlsx`**: Area in sq meters of the four strata, alongside the number of pixels per strata (0.00025x0.00025 deg resolution, or ~30x30m)
