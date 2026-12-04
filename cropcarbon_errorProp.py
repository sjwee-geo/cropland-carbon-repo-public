'''This script propagates aboveground biomass density (AGBD) uncertainty for tree-to-cropland (T2C) conversion across 0.05° (5-km) grids within 10x10 degree tiles.
Combines non-parametric bootstrap resampling of GEDI footprints (sampling with replacement across the tile) with pre-resampled parametric AGBD realizations across 100 bootstrap iterations (run in four splits of 25).
For each iteration, T2C pixels are matched to nearby quality-filtered GEDI footprints based on Year 2000 tree cover (±10%) and canopy height (±3 m) thresholds within standard (±0.15°) or extended (±0.20°) search neighborhoods.
Outputs multi-band GeoTIFF rasters containing the search status flag and 100 realizations of mean AGBD loss (Mg/ha) per 5-km grid cell. (see end of gedi_matching_2 function for a full list of outputs)
It is based on the space-for-time matching algorithm in cropcarbon_algorithm_v8_1.py.

Required files:
- T2C mask at 30m res (.tif)
- Tree cover extent 30m res for year 2000 (.tif)
- Tree height 30m res for year 2000 (.tif)
- 5x5 km grids (.gpkg)
- 4x GEDI L4A files, with each footprint containing 25 resampled AGBD predictions (total 100) required for error propagation, filtered to T2C areas only (.gpkg)
- 1x GEDI L4A files, using original L4A predictions from the default GEDI product (each footprint only has one prediction), filtered to T2C areas only (.gpkg)

NOTE: Change gedi_dist variable to adjust GEDI footprint search window in gedi_matching() function

Last updated: 2026-12-03 by Shi Jun Wee (sjwee@umd.edu)'''

# %% Import packages
import geopandas as gpd
import rasterio
import numpy as np
import warnings
import multiprocessing
import os
import pandas as pd

import rasterio.windows
import time
import gc
import pyogrio

# %% misc functions

def coord2suffix(max_lat,min_lon):
    '''
    This function converts input coordinates (e.g. -50,-50) to suffix format (e.g. 50S,050W) \n
    2 input arguments required: lat, lon respectively \n
    Output lat will have two digits (e.g. 00N, 50S) and lon will have three digits (e.g. 000E, 060W) '''

    lat_suffix = 'N' if max_lat >= 0 else 'S'
    lon_suffix = 'E' if min_lon >= 0 else 'W'
    lat_tl = f"{abs(max_lat):02d}{lat_suffix}"
    lon_tl = f"{abs(min_lon):03d}{lon_suffix}"

    return lat_tl, lon_tl

# %% ========================================== 5KM ALGORITHM ==========================================
# one process = one tile; more efficient for mass processing
# Resolution: 0.05 degree (5-km)

def gedi_matching_2(grid_num:int,tc_range=10,th_range=3,gedi_dist=0.15,ext_dist=0.2):
    '''
    This function matches GEDI footprints with forest to cropland pixels and computes subsequent carbon loss \n
    Input argument: List or array of grid numbers, ranging from 0 to 39999 \n
    An array is output and passed to the main function (carbon_estimate) \n
    Updated 2024-05-03 to fix tc_masked being given the wrong transform information (pixel offset of 404 not applied) \n
    
    Parameters:
        - tc_range -> Tree cover 2000 accepted difference (%)
        - th_range -> Tree height change 2000-2020 accepted difference (m)
        - gedi_dist -> GEDI search dist from bounds in deg
        - ext_dist -> extended GEDI search dist from bounds on both sides in deg
        - cf -> carbon to dry biomass fraction. Not applied anymore to directly obtain AGB (2025-03-10)'''

    if (grid_num+1) % 100 == 0:
        print(f'Tile {coord_suffix[0]} {coord_suffix[1]} (Split {split}/3): Grid {grid_num+1}/40000')

    # Per grid output
    res = np.zeros(26).astype('float32') # col 0: grid type, col 1-25: mean AGBD per iteration (Mg/ha)

    # Select 5km grid
    grid1 = grids.iloc[[grid_num]]
    bound = grid1.total_bounds

    # Extact tc, th values per grid with FC mask applied -> for GEDI matching
    window = rasterio.windows.from_bounds(bound[0],
                                          bound[1],
                                          bound[2],
                                          bound[3],
                                          xform) # Convert pixel coord to array index
    row1 = round(window.row_off)
    col1 = round(window.col_off)
    row2 = row1 + round(window.height)
    col2 = col1 + round(window.width)
    tc_masked_5km = tc_masked[row1:row2,col1:col2].flatten()
    th_masked_5km = th_masked[row1:row2,col1:col2].flatten()

    # Array containing tc, th values per pixel -> used for GEDI matching
    # Columns: [0] TC, [1] TH2000
    match_arr = np.zeros((len(tc_masked_5km),2))
    match_arr[:,0] = tc_masked_5km
    match_arr[:,1] = th_masked_5km
    match_arr = match_arr[~np.isnan(match_arr[:,0])]

    if len(match_arr) > 0: # Run only if there are F-C pixels

        # Search GEDI footprints in 35-by-35km zone (default window size)
        # Columns: [0] AGBD, [1] AGBD_se, [2] TC, [3] TH2000, [4] TH2020, [5] Track
        grid_bounds = tuple(bound)
        gedi_search_bounds = (grid_bounds[0] - gedi_dist,
                              grid_bounds[1] - gedi_dist,
                              grid_bounds[2] + gedi_dist,
                              grid_bounds[3] + gedi_dist)
        grid_info = gpd.read_file(filename=f70, # remember there is a scale factor applied!
                                  bbox=gedi_search_bounds,
                                  fid_as_index=True).drop(columns=['geometry']).reset_index().to_numpy()
        fid = grid_info[:,0].astype('int32') # use this for non-parametric sampling
        col_order = [1,2,4,6,5,3]
        grid_gedi_subset2 = grid_info[:,col_order].astype('float32') # use this for matching (scaled)
        grid_gedi_subset2[:,[2,3,4]] = grid_gedi_subset2[:,[2,3,4]]/1e2
        resampled_AGBD = grid_info[:,7:].astype('float32')/1e1

        # count instances when a specific FID was sampled w/ replacement for each iteration
        counts = []
        for i in range(25):
            uniques, counts_in_arr2 = np.unique(id_random_split[:,i], return_counts=True)
            idx = np.searchsorted(uniques, fid)
            valid = (idx < len(uniques)) & (uniques[np.minimum(idx, len(uniques) - 1)] == fid)
            tmp = np.where(valid, counts_in_arr2[np.minimum(idx, len(counts_in_arr2) - 1)], 0)
            counts.append(tmp)
        counts = np.stack(counts,axis=1)
        # final output shape (var counts): n_fids, 25. each row is a target fid. corresponds to grid_gedi_subset2/fid (n rows)

        # Grid pixel info: [0] TC, [1] TH2000, [2-101] Pixel mean AGBD loss per iteration
        # Each row represents FC pixel info in the current 5-by-5 km grid
        grid_stats = np.hstack((match_arr, np.zeros((len(match_arr),25))))

        # drop zeros
        zeros_idx = (grid_gedi_subset2[:,0] > 0)

        # apply weights to AGBD data - based on how many times each GEDI footprint was sampled
        # p_agbd_all = resampled_AGBD * counts

        # pixel statistics
        # find rows where all matching three conditions are met
        m1 = np.abs(match_arr[:, 0, None] - grid_gedi_subset2[:,2]) <= tc_range
        m2 = np.abs(match_arr[:, 1, None] - grid_gedi_subset2[:,3]) <= th_range
        m3 = np.abs(match_arr[:, 1, None] - grid_gedi_subset2[:,4]) <= th_range
        match_idx = m1 & m2 & m3 # Shape: (p, n_footprints); p = pixels in 5-km grid

        # mask randomly sampled footprints. Shape: (100, n_footprints)
        sampled_mask = (counts > 0).T

        # combine masks: (1) matched (2) not zero (3) sampled. Shape: (p, 100, n_footprints)
        footprint_mask = (
            match_idx[:, None, :]
            & sampled_mask[None, :, :]
            & zeros_idx[None, None, :]
            )

        # !!! PER PIXEL !!!
        # Match grid and GEDI footprint tree cover, tree height at pixel level
        # for p in range(len(match_arr)): # loop through valid pixels

        # --- PRE-COMPUTE TRACK MATRIX ONCE BEFORE THE LOOP ---
        tracks = grid_gedi_subset2[:, 5]
        unique_tracks = np.unique(tracks)
        # Shape: (N_tracks, N_footprints) - True if footprint belongs to track
        # track_matrix = (tracks == unique_tracks[:, None])

        # select GEDI footprints per pixel; loop through resampled iterations
        for i in range(25):

            # mask shape for iteration i across ALL pixels: (n_pixels, n_footprints)
            current_mask = footprint_mask[:, i, :]

            # tracks per pixel: replace masked-out footprints with NaN/invalid value (-1)
            tracks_masked = np.where(current_mask, grid_gedi_subset2[:, 5], -1)

            # count tracks per pixel with >= 5 footprints
            unique_tracks = np.unique(grid_gedi_subset2[:, 5])
            p_ntracks = np.zeros(len(match_arr), dtype=int)
            for trk in unique_tracks:
                p_ntracks += (np.sum(tracks_masked == trk, axis=1) >= 5)

            # apply weights and mask to compute sums across footprints (axis=1) for all pixels
            weights = counts[:, i] # Shape: (n_footprints,)
            agbd_vals = resampled_AGBD[:, i] * weights

            agbd_sum = np.sum(agbd_vals * current_mask, axis=1)    # Shape: (n_pixels,)
            sum_counts = np.sum(weights * current_mask, axis=1)  # Shape: (n_pixels,)

            # compute mean AGBD for all pixels; assign NaN if < 2 tracks or sum_counts == 0
            valid = (p_ntracks >= 2) & (sum_counts > 0)
            p_agbd_mean = np.where(valid, agbd_sum / np.maximum(sum_counts, 1), np.nan)

            # append to grid statistics for iteration i (column 2+i)
            grid_stats[:, 2+i] = p_agbd_mean

        # Number of FC pixels that were successfully matched to GEDI
        grid_npixels = np.count_nonzero(~np.isnan(grid_stats[:,2:]),axis=0)

        # Mean AGBD per grid
        if np.any(grid_npixels > 0): # proceed as long any iteration has successfully pixel-footprint matching
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", category=RuntimeWarning)
                grid_cd_mean = np.nanmean(grid_stats[:,2:],axis=0) # [outpt] mean AGBD, 100 columns (Mg/ha)
            grid_type = 1 # [outpt] standard search

        else: # CASE 2 / 0: Valid F-C pixels but no matching GEDI footprint in 35-by-35 km search zone

            # Extend GEDI search zone from 35-by-35 to 45-by-45 km (updated v4.1)
            grid_search_bounds_ext = (grid_bounds[0] - ext_dist,
                                      grid_bounds[1] - ext_dist,
                                      grid_bounds[2] + ext_dist,
                                      grid_bounds[3] + ext_dist)
            grid_info = gpd.read_file(filename=f70, # remember there is a scale factor applied!
                                      bbox=grid_search_bounds_ext,
                                      fid_as_index=True).drop(columns=['geometry']).reset_index().to_numpy()
            fid = grid_info[:,0].astype('int32') # use this for non-parametric sampling
            col_order = [1,2,4,6,5,3]
            grid_gedi_subset2 = grid_info[:,col_order].astype('float32') # use this for matching (scaled)
            grid_gedi_subset2[:,[2,3,4]] = grid_gedi_subset2[:,[2,3,4]]/1e2
            resampled_AGBD = grid_info[:,7:].astype('float32')/1e1

            # count instances when a specific FID was sampled w/ replacement for each iteration
            counts = []
            for i in range(25):
                uniques, counts_in_arr2 = np.unique(id_random_split[:,i], return_counts=True)
                idx = np.searchsorted(uniques, fid)
                valid = (idx < len(uniques)) & (uniques[np.minimum(idx, len(uniques) - 1)] == fid)
                tmp = np.where(valid, counts_in_arr2[np.minimum(idx, len(counts_in_arr2) - 1)], 0)
                counts.append(tmp)
            counts = np.stack(counts,axis=1) # NOTE: counts should correspond to fid/grid_gedi_subset2 (n rows)

            # Grid pixel info: [0] TC, [1] TH2000, [2-101] Pixel mean AGBD loss per iteration
            # Each row represents FC pixel info in the current 5-by-5 km grid
            grid_stats = np.hstack((match_arr, np.zeros((len(match_arr),25))))

            # drop zeros
            zeros_idx = (grid_gedi_subset2[:,0] > 0)

            # apply weights to AGBD data - based on how many times each GEDI footprint was sampled
            # p_agbd_all = resampled_AGBD * counts

            # pixel statistics
            # find rows where all matching three conditions are met
            m1 = np.abs(match_arr[:, 0, None] - grid_gedi_subset2[:,2]) <= tc_range
            m2 = np.abs(match_arr[:, 1, None] - grid_gedi_subset2[:,3]) <= th_range
            m3 = np.abs(match_arr[:, 1, None] - grid_gedi_subset2[:,4]) <= th_range
            match_idx = m1 & m2 & m3 # Shape: (p, n_footprints); p = pixels in 5-km grid

            # mask randomly sampled footprints. Shape: (100, n_footprints)
            sampled_mask = (counts > 0).T

            # combine masks: (1) matched (2) not zero (3) sampled. Shape: (p, 100, n_footprints)
            footprint_mask = (
                match_idx[:, None, :]
                & sampled_mask[None, :, :]
                & zeros_idx[None, None, :]
                )

            # Match grid and GEDI footprint tree cover, tree height at pixel level

            # --- PRE-COMPUTE TRACK MATRIX ONCE BEFORE THE LOOP ---
            tracks = grid_gedi_subset2[:, 5]
            unique_tracks = np.unique(tracks)
            # Shape: (N_tracks, N_footprints) - True if footprint belongs to track
            # track_matrix = (tracks == unique_tracks[:, None])

            # select GEDI footprints per pixel; loop through resampled iterations
            for i in range(25):

                current_mask = footprint_mask[:, i, :]

                # tracks per pixel: replace masked-out footprints with NaN/invalid value (-1)
                tracks_masked = np.where(current_mask, grid_gedi_subset2[:, 5], -1)

                # count tracks per pixel with >= 5 footprints
                unique_tracks = np.unique(grid_gedi_subset2[:, 5])
                p_ntracks = np.zeros(len(match_arr), dtype=int)
                for trk in unique_tracks:
                    p_ntracks += (np.sum(tracks_masked == trk, axis=1) >= 5)

                # apply weights and mask to compute sums across footprints (axis=1) for all pixels
                weights = counts[:, i] # Shape: (n_footprints,)
                agbd_vals = resampled_AGBD[:, i] * weights

                agbd_sum = np.sum(agbd_vals * current_mask, axis=1)    # Shape: (n_pixels,)
                sum_counts = np.sum(weights * current_mask, axis=1)  # Shape: (n_pixels,)

                # compute mean AGBD for all pixels; assign NaN if < 2 tracks or sum_counts == 0
                valid = (p_ntracks >= 2) & (sum_counts > 0)
                p_agbd_mean = np.where(valid, agbd_sum / np.maximum(sum_counts, 1), np.nan)

                # append to grid statistics for iteration i (column 2+i)
                grid_stats[:, 2+i] = p_agbd_mean

            # Number of FC pixels that were successfully matched to GEDI
            grid_npixels = np.count_nonzero(~np.isnan(grid_stats[:,2:]),axis=0)

            # Mean AGBD per grid (std dev added on 2025-03-29)
            if np.any(grid_npixels > 0): # proceed as long any iteration has successfully pixel-footprint matching
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", category=RuntimeWarning)
                    grid_cd_mean = np.nanmean(grid_stats[:,2:],axis=0) # [outpt] mean AGBD, 100 columns (Mg/ha)
                grid_type = 2 # [outpt] extended search

            else: # F-C pixels present but still no matching GEDI footprints in extended search zone
                grid_cd_mean = np.repeat(np.nan,25)
                grid_type = 0

    else: # CASE -1: No F-C pixels in grid
        grid_cd_mean = np.repeat(np.nan,25)
        grid_type = -1

    # output
    res[0] = grid_type # -1 to 2
    res[1:26] = grid_cd_mean # Mg/ha

    return res


def carbon_estimate_2(tl_coord:tuple,start_yr=2019,end_yr=2023,n_processes=25):
    '''This is the main function to estimate the AGBD uncertainty of T2C, outputting a tif file with 100 bands, each band containing an AGBD estimate \n
    The function checks and reads the necessary raster data to identify the forest to cropland pixels \n
    Input argument is a tuple, or list of tuples, of the coordinates (in lat, lon) of the top left corner of the 10-by-10 degree tile (e.g. 10,100 for 10N,100E) \n
    A geotiff file containing the results is output at 5-km spatial resolution \n
    Updated 2026-09-14 to take in multiple GEDI GPKG files for error propagation '''

    start_time = time.time()
    global grids, tc_masked, th_masked, xform, coord_suffix, f70, id_random_split, row_id, split
    coord_suffix = coord2suffix(tl_coord[0],tl_coord[1])

    # output directory setup ### CHANGE PATH ACCORDINGLY
    output_dir = '../carbon-loss-estimates/full-iteration-08-1-errprop/Year_%d_%d/00' % (start_yr,end_yr) # change accordingly
    if not os.path.exists(output_dir):
        os.makedirs(output_dir,exist_ok=True)

    # Output file path of results
    splits_to_run = []
    for s in range(4):
        ofn = f'Carbon_est_{coord_suffix[0]}_{coord_suffix[1]}_{s}.tif'
        ofp = os.path.join(output_dir, ofn)
        f70_check = f'../GEDI-data/03_L4A_tiled_10deg_filtered2_TCConly_resampled/GEDI_L4A_{coord_suffix[0]}_{coord_suffix[1]}_{s}.gpkg' ### CHANGE PATH ACCORDINGLY

        # Only add split to queue if input GPKG exists AND the final output GeoTIFF is missing
        if os.path.exists(f70_check) and not os.path.exists(ofp):
            splits_to_run.append(s)

    if not splits_to_run:
            print(f'Skipping tile {coord_suffix[0]}, {coord_suffix[1]} ({start_yr}-{end_yr}!)')
            return

    # Check for other required files ### CHANGE PATH ACCORDINGLY
    # f0 = '../FC_mask/02_use_new_crop_map/10_tiles_10d_FCmask_adj_ext_%d_%d/Mask_FC_%s_%s.tif' % (start_yr,end_yr,coord_suffix[0],coord_suffix[1]) # 2012 onwards
    f0 = '../FC_mask/02_use_new_crop_map/05_tiles_10d_nofilter_ext_%d_%d/Mask_FC_%s_%s.tif' % (start_yr,end_yr,coord_suffix[0],coord_suffix[1]) # pre-2011
    f4 = '../GLAD-data/Treecover2000_ext/Treecover2000_ext_%s_%s.tif' % coord_suffix
    f6 = '../data-processing/grids-5km/Grid_5km_%s_%s.gpkg' % coord_suffix
    f7 = '../GEDI-data/03_L4A_tiled_10deg_filtered2_TCConly/GEDI_L4A_%s_%s_T2C.gpkg' % coord_suffix
    f9 = '../GLAD-data/Treeheight_ext/Treeheight_ext_2000_%s_%s.tif' % coord_suffix # updated 2024-09-29
    required = [f0,f4,f6,f7,f9]

    # # Run only if there is (1) GEDI coverage w/ secondary filter applied, and (2) no pre-existing results 
    # if os.path.exists(f70) and not os.path.exists(ofp):
    #     print('Checking for required files for tile %s, %s (%d-%d)...' % (coord_suffix[0],coord_suffix[1],start_yr,end_yr))
    for file in required:
        if not os.path.exists(file):
            print('%s does not exist' % os.path.basename(file))
            return

    # Load required files
    with rasterio.open(f0) as src: # FC mask (cleaned)
        fc_mask = src.read(1)
        fc_bounds = src.bounds
        xform = src.transform

    with rasterio.open(f4) as src: # Tree cover 2000
        treecover_data = src.read(1)
        treecover_bounds = src.bounds

    with rasterio.open(f9) as src: # Tree height 2000
        th2000_data = src.read(1)
        th2000_bounds = src.bounds

    grids = gpd.read_file(f6)

    # Apply FC mask to tree cover 2000, tree height 2000, for GEDI matching
    tc_masked = np.where(fc_mask,treecover_data,np.nan).astype('float32')
    th_masked = np.where(fc_mask,th2000_data,np.nan).astype('float32')

    # Discard unused data
    del treecover_data, th2000_data, fc_mask
    gc.collect()

    # ALGORITHM COMMENCES HERE
    # ERROR PROP --- Non-parametric bootstrap sampling of footprints across entire 10d tile (w/ replacement)
    np.random.seed(42)
    info = pyogrio.read_info(f7)
    num_rows = info['features']         # n GEDI footprints per 10d tile
    n = 100                             # n resampled AGBDs per GEDI footprint
    row_id = np.arange(1,num_rows+1)    # +1 to match fid as index
    id_random = np.random.choice(row_id, size=(num_rows,n), replace=True).astype('int32')

    # run for each split (4 runs of 25 resampled AGBDs each)
    for split in splits_to_run:
        print('Commencing algorithm for tile %s, %s, %d-%d (Split %d/4)' % (coord_suffix[0],coord_suffix[1],start_yr,end_yr,(split+1)))
        ofn = f'Carbon_est_{coord_suffix[0]}_{coord_suffix[1]}_{split}.tif'
        ofp = os.path.join(output_dir, ofn)
        f70 = f'../GEDI-data/03_L4A_tiled_10deg_filtered2_TCConly_resampled/GEDI_L4A_{coord_suffix[0]}_{coord_suffix[1]}_{split}.gpkg' ### CHANGE PATH ACCORDINGLY

        id_random_split = id_random[:,split*25:(split+1)*25] # split into 4x25 resampled AGBDs

        # if os.path.exists(ofp) or not os.path.exists(f70):
        #     print('Output file already exists or resampled GEDI file does not exist. Skipping tile %s, %s, Split %d/4' % (coord_suffix[0],coord_suffix[1],(split+1)))
        #     continue

        # Estimate AGBD (single processing)
        # grid_num = np.array([13233,13234,13433,13434,13633])
        # grid_num = np.array([13433])
        # grid_num = np.array([7972])
        # res = list(map(gedi_matching_2,grid_num))
        # return res

        # Estimate AGBD (multi-processing)
        grid_num = np.arange(0,len(grids))
        pool = multiprocessing.Pool(processes=n_processes)
        try:
            res2 = np.array(list(pool.imap(gedi_matching_2, grid_num, chunksize=25)), dtype='float32')
        finally:
            pool.close()
            pool.terminate()
            pool.join()

        # with multiprocessing.Pool(processes=n_processes) as pool:
        #     res2 = np.array(list(pool.imap(gedi_matching_2,grid_num))).astype('float32')

        # Pad output array (for trials only)
        if len(res2) != len(grids):
            pad_length = len(grids) - len(res2)
            res2 = np.pad(res2,((0,pad_length),(0,0)))

        # Write results to raster
        px_size = 0.05 # 5km
        x, y = tl_coord[1], tl_coord[0] # origin (top left corner)
        transform = rasterio.transform.from_origin(x,y,px_size,px_size)
        with rasterio.open(ofp,'w',
                        driver='GTiff',
                        height=200,
                        width=200,
                        count=res2.shape[1], # 101 bands (grid type, followed by AGBD estimates)
                        dtype='float32',
                        crs='EPSG:4326',
                        transform=transform,
                        compress='lzw') as output_raster:
            for i in range(res2.shape[1]):
                output_raster.write(res2[:,i].reshape(200,200,order='F'),i+1)

        print("--- %s seconds taken for tile %s, %s ---" % (round(time.time() - start_time,2),coord_suffix[0],coord_suffix[1]))

