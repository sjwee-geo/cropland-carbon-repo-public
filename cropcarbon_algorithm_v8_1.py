'''Main algorithm for forest-to-cropland (F-C) carbon loss estimation 
This script searches for valid GEDI footprints in 35-by-35 km neighborhood around F-C pixel
To simplify searching, search zone will be confined to 35-by-35 km grids

Changelog:
v3.2 -> Fixed counting F-C pixels across extended neighborhood instead of immediate neighborhood (2024-08-22)
v4.1 -> Added new tree height change criteria, incorporating updated GLAD tc loss data, and neighborhood (35-by-35 instead of 5-by-5 km for standard search)
v5.1 -> New window size of 0.35-by-0.35 deg, switched algorithm to one tile = one process
v6.1 -> Using FC masks that are already pre-made and cleaned
v7.1 -> Use FC masks which do not have isolated pixels/pixel blocks/narrow crop change lines removed
v8.1 -> Use FC masks that were adjusted for 2012-15, 2016-19, and 2020-23 epochs (pixel transfer from new crop maps). This version is used for the manuscript \n
2004-07 and 2008-11 AGB loss estimates are unchanged from v7.1 and therefore not re-processed

Required files:
- Cropland extent 2003 and 2019 (tif)
- Tree cover loss 2000-22 (tif)
- Tree cover extent 2000 (tif)
- TanDEM slope 30m data tbd (tif)
- 5km grids (gpkg)
- GEDI L4A footprints, concatenated to 10 degree tiles, with primary and secondary filtering already applied (gpkg)

NOTE: Change gedi_dist variable to adjust GEDI footprint search window in gedi_matching() function  

Last updated: 2026-12-03 by Shi Jun Wee (sjwee@umd.edu)'''

# %% Import packages
import geopandas as gpd
import rasterio
import numpy as np
import warnings
import multiprocessing
import os

import rasterio.windows
import time
import shapely
import glob
import subprocess
import gc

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

    if (grid_num+1) % 1000 == 0:
        print('Grid %d/%d' % (grid_num+1,40000))

    # Per grid output
    res = np.zeros(11).astype('float32')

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

    # Number of GEDI footprints per 5 km grid
    grid_bounds = tuple(bound)
    grid_5km_gedi = gpd.read_file(f7,bbox=grid_bounds)
    grid_5km_gedi = grid_5km_gedi.drop(['geometry','Track'],axis=1)
    grid_ngedi = len(grid_5km_gedi) # n GEDI footprints per 5 km grid
    if grid_ngedi == 1:
        if np.all(np.isnan(np.array(grid_5km_gedi))) == True:
            grid_ngedi = 0 # Adjust for blank geodataframes
    
    # Search GEDI footprints in 15km zone (default)
    # Columns: [0] AGBD, [1] AGBD_se, [2] TC, [3] TH2000, [4] TH2020
    gedi_search_bounds = (grid_bounds[0] - gedi_dist,
                          grid_bounds[1] - gedi_dist,
                          grid_bounds[2] + gedi_dist,
                          grid_bounds[3] + gedi_dist)
    grid_gedi_subset = gpd.read_file(f7,bbox=gedi_search_bounds)[['AGBD','AGBD_SE','TC','TH2000','TH2020','Track']]
    grid_gedi_subset2 = np.array(grid_gedi_subset) # to array

    # LAST MINUTE FOOTPRINT FILTERS
    # Remove footprints with AGBD <= 0 (new on 2024-11-15)
    grid_gedi_subset2 = grid_gedi_subset2[grid_gedi_subset2[:,0] > 0]

    # Match F-C pixels to GEDI footprints
    if len(match_arr) > 0: # Run if there are F-C pixels

        # Grid pixel info: [0] TC, [1] TH2000, [2] Pixel mean AGBD loss, [3] Pixel mean AGBD std dev
        # Each row represents F-C pixel info in the current 5 km grid
        grid_stats = np.hstack((match_arr,np.empty((len(match_arr),2))))

        # !!! PER PIXEL !!!
        # Match grid and GEDI footprint tree cover, tree height at pixel level
        for p in range(len(match_arr)): # loop through valid pixels

            # pixel statistics
            # find rows where all matching three conditions are met
            m1 = np.abs(match_arr[p,0] - grid_gedi_subset2[:,2]) <= tc_range
            m2 = np.abs(match_arr[p,1] - grid_gedi_subset2[:,3]) <= th_range
            m3 = np.abs(match_arr[p,1] - grid_gedi_subset2[:,4]) <= th_range
            match_idx = m1 & m2 & m3

            # selected GEDI footprints per pixel
            # columns: [0] AGBD, [1] AGBD_se, [2] TC, [3] TH2000, [4] TH2020, [5] Track
            p_gedi_selected = grid_gedi_subset2[match_idx]
            p_agbd = p_gedi_selected[:,0]
            # condition to estimate AGBD per pixel: at least 2 tracks, each with at least 5 quality footprints
            p_ntracks = np.count_nonzero(np.unique(p_gedi_selected[:,5],return_counts=True)[1] >= 5) # n tracks with at least 5 quality footprints
            if p_ntracks >= 2:
                p_agbd_mean = np.mean(p_agbd) # compute mean AGBD for current pixel
                p_agbd_std = np.std(p_agbd)
            else:
                p_agbd_mean = np.nan # pixel mean AGBD
                p_agbd_std = np.nan

            # append to grid statistics
            grid_stats[p,2] = p_agbd_mean
            grid_stats[p,3] = p_agbd_std

        # Derive grid statistics
        grid_npixels = np.count_nonzero(~np.isnan(grid_stats[:,2])) # [outpt] num of F-C px used to calc grid C loss (unit: count)
        grid_npixels_nan = np.count_nonzero(np.isnan(grid_stats[:,2])) # [outpt] num of F-C px NOT used to calc grid C loss (count)

        # Mean AGBD loss AND AGBD std dev per grid (std dev added on 2025-03-29)
        if grid_npixels > 0: # presence of F-C px with matching GEDI footprints in 5 km grid
            grid_stats2 = grid_stats[~np.isnan(grid_stats[:,2])] # remove nan for calc
            grid_cd_mean = np.nanmean(grid_stats2[:,2]) # [outpt] mean AGBD loss (Mg/ha)
            grid_cd_std = np.sqrt(np.nansum(np.square(grid_stats2[:,3]))) / np.sqrt(grid_npixels) # [output] AGBD loss std dev (Mg/ha)
            grid_type = 1 # [outpt] standard search

        else: # CASE 2 / 0: Valid F-C pixels but no matching GEDI footprint in 35-by-35 km search zone

            # Extend GEDI search zone from 35-by-35 to 45-by-45 km (updated v4.1)
            grid_search_bounds_ext = (grid_bounds[0] - ext_dist,
                                      grid_bounds[1] - ext_dist,
                                      grid_bounds[2] + ext_dist,
                                      grid_bounds[3] + ext_dist)

            # GEDI footprint info in extended grid            
            grid_gedi_subset = gpd.read_file(f7,bbox=grid_search_bounds_ext)[['AGBD','AGBD_SE','TC','TH2000','TH2020','Track']]
            grid_gedi_subset2 = np.array(grid_gedi_subset) # to array
            # Columns: [0] AGBD, [1] AGBD_se, [2] TC, [3] TH2000, [4] TH2020, [5] Track

            # LAST MINUTE FOOTPRINT FILTERS
            # Remove footprints with AGBD <= 0 (new on 2024-11-15)
            grid_gedi_subset2 = grid_gedi_subset2[grid_gedi_subset2[:,0] > 0]

            # Grid pixel info: [0] TC, [1] TH2000, [2] Mean pixel AGBD loss, [3] Pixel mean AGBD std dev
            # Each row represents F-C pixel info in the current 5 km grid
            grid_stats = np.hstack((match_arr,np.empty((len(match_arr),2))))

            # Match grid and GEDI footprint tree cover, tree height at pixel level
            for p in range(len(match_arr)): # loop through valid pixels

                # pixel statistics
                # find rows where all matching three conditions are met
                m1 = np.abs(match_arr[p,0] - grid_gedi_subset2[:,2]) <= tc_range
                m2 = np.abs(match_arr[p,1] - grid_gedi_subset2[:,3]) <= th_range
                m3 = np.abs(match_arr[p,1] - grid_gedi_subset2[:,4]) <= th_range
                match_idx = m1 & m2 & m3

                # selected GEDI footprints per pixel
                # columns: [0] AGBD, [1] AGBD_se, [2] TC, [3] TH2000, [4] TH2020, [5] Track
                p_gedi_selected = grid_gedi_subset2[match_idx]
                p_agbd = p_gedi_selected[:,0]
                # condition to estimate AGBD per pixel: at least 2 tracks, each with at least 5 quality footprints
                p_ntracks = np.count_nonzero(np.unique(p_gedi_selected[:,5],return_counts=True)[1] >= 5) # n tracks with at least 5 quality footprints
                if p_ntracks >= 2:
                    p_agbd_mean = np.mean(p_agbd)
                    p_agbd_std = np.std(p_agbd)
                else:
                    p_agbd_mean = np.nan # pixel mean AGBD
                    p_agbd_std = np.nan

                # append to grid statistics
                grid_stats[p,2] = p_agbd_mean
                grid_stats[p,3] = p_agbd_std

            # Derive grid statistics
            grid_npixels = np.count_nonzero(~np.isnan(grid_stats[:,2])) # [outpt] num of px used in grid calc (unit: count)
            grid_npixels_nan = np.count_nonzero(np.isnan(grid_stats[:,2])) # [outpt] num of px NOT used in grid calc (count)

            # Mean AGBD loss per grid (no more std dev, std err as of 2024-10-07 -> to replace with CI95)
            if grid_npixels > 0: # presence of F-C px with matching GEDI footprints in 5 km grid
                grid_stats2 = grid_stats[~np.isnan(grid_stats[:,2])] # remove nan for calc
                grid_cd_mean = np.nanmean(grid_stats2[:,2]) # [outpt] mean AGBD loss (Mg/ha)
                grid_cd_std = np.sqrt(np.nansum(np.square(grid_stats2[:,3]))) / np.sqrt(grid_npixels) # [output] AGBD loss std dev (Mg/ha)
                grid_type = 2 # [outpt] extended search

            else: # F-C pixels present but still no matching GEDI footprints in extended search zone
                grid_cd_mean = np.nan
                grid_cd_std = np.nan
                grid_type = 0

    else: # CASE -1: No F-C pixels in grid
        grid_npixels, grid_npixels_nan, grid_cd_mean, grid_cd_std = np.repeat(np.nan,4)
        grid_type = -1

    # calculate grid area corrected for longitudinal distortion
    # apply Haversine Equation
    R = 6371 # in km
    h_grid = 0.05 # in deg
    w_grid = 0.05 # in deg
    d_meridian = R * h_grid*np.pi/180 # distance along north-south // constant (km)
    lat = (grid1.bounds.maxy.iloc[0] + grid1.bounds.miny.iloc[0])/2 # latitude at grid centroid (in deg)
    d_parallel = R * np.cos(lat*np.pi/180) * np.abs(w_grid*np.pi/180) # distance along east-west // varies (km)
    grid_area = d_meridian*d_parallel # km2

    # output
    res[1] = grid_cd_mean # unit: Mg/ha
    res[3] = grid_npixels
    res[4] = grid_npixels_nan
    res[7] = grid_type
    res[8] = grid_ngedi

    # other output properties
    res[5] = res[3] + res[4] # [outpt] total F-C pixels (count)
    res[2] = (res[5]/40000)*grid_area*100 # [outpt] area of ALL F-C pixels (ha)
    res[6] = 100 * (res[3] / res[5]) # [outpt] % of F-C pixels used
    res[0] = res[1] * res[2] / 10**3 # [outpt] mean AGB loss (Gg)

    # std dev/error (added 2025-03-30)
    res[9] = grid_cd_std # unit: Mg/ha
    res[10] = res[9] * res[2] / 10**3 # [output] mean AGB loss (Gg)

    # if (grid_num+1) % 100 == 0: print('Currently at grid %d of %d for tile %s,%s (%d-%d)' % (grid_num+1,40000,coord_suffix[0],coord_suffix[1],start_yr,end_yr))

    '''Output array (res) contains:
    [0] mean AGB loss (Gg)
    [1] mean AGBD loss (Mg/ha)
    [2] area of ALL FC pixels (not just matched pixels) with Harversine Equation applied (ha) (updated 2025-08-04)
    [3] num of F-C pixels matched (count)
    [4] num of F-C pixels NOT matched (count) -> no matching GEDI footprints
    [5] total F-C pixels (count)
    [6] % of F-C pixels successfully matched
    [7] status -> (-1) no valid pixels (0) valid pixels but no GEDI match (1) standard search (2) extended search
    [8] number of GEDI footprints (after primary and secondary filtering) per grid (count)
    [9] AGBD loss std (Mg/ha)
    [10] AGB loss std (Gg)
    NOTE: All outputs are per 5-km grid; F-C pixels = forest-to-cropland pixels // +1 to get band number in output tif'''

    return res


def carbon_estimate_2(tl_coord:tuple,start_yr=2015,end_yr=2019,n_processes=60):
    '''This is the main function to estimate carbon loss from forest to cropland conversion \n
    The function checks and reads the necessary raster data to identify the forest to cropland pixels \n
    Input argument is a tuple, or list of tuples, of the coordinates (in lat, lon) of the top left corner of the 10-by-10 degree tile (e.g. 10,100 for 10N,100E) \n
    A geotiff file containing the results is output at 5-km spatial resolution \n
    Updated 2024-05-03 as full GEDI data no longer needs to be read using gedi_matching function'''

    start_time = time.time()
    global grids, tc_masked, th_masked, xform, f7, coord_suffix
    coord_suffix = coord2suffix(tl_coord[0],tl_coord[1])

    # Output file path of results
    output_dir = '../carbon-loss-estimates/full-iteration-08-1/Year_%d_%d/00' % (start_yr,end_yr) # change accordingly
    if not os.path.exists(output_dir):
        os.makedirs(output_dir,exist_ok=True)
    ofn = 'Carbon_est_%s_%s.tif' % coord_suffix
    ofp = os.path.join(output_dir,ofn)

    # Check for required files
    f0 = '../FC_mask/02_use_new_crop_map/10_tiles_10d_FCmask_adj_ext_%d_%d/Mask_FC_%s_%s.tif' % (start_yr,end_yr,coord_suffix[0],coord_suffix[1])
    f4 = '../GLAD-data/Treecover2000_ext/Treecover2000_ext_%s_%s.tif' % coord_suffix
    f6 = '../data-processing/grids-5km/Grid_5km_%s_%s.gpkg' % coord_suffix
    f7 = '../GEDI-data/03_L4A_tiled_10deg_filtered2/GEDI_L4A_%s_%s.gpkg' % coord_suffix
    f9 = '../GLAD-data/Treeheight_ext/Treeheight_ext_2000_%s_%s.tif' % coord_suffix # updated 2024-09-29
    required = [f0,f4,f6,f7,f9]

    # Run only if there is (1) GEDI coverage w/ secondary filter applied, and (2) no pre-existing results 
    if os.path.exists(f7) and not os.path.exists(ofp):
        print('Checking for required files for tile %s, %s (%d-%d)...' % (coord_suffix[0],coord_suffix[1],start_yr,end_yr))
        for file in required:
            if not os.path.exists(file):
                raise FileNotFoundError('%s does not exist' % os.path.basename(file))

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

        # Check if bounds of all raster files match
        # fc_bounds = tuple(np.round(np.array(fc_bounds),4))
        # treecover_bounds = tuple(np.round(np.array(treecover_bounds),4))
        # th2000_bounds = tuple(np.round(np.array(th2000_bounds),4))
        # if not fc_bounds == treecover_bounds == th2000_bounds:
        #     raise RuntimeError('Bounds of raster files for tile %s, %s do not match' % (coord_suffix))

        # Apply FC mask to tree cover 2000, tree height 2000, for GEDI matching
        tc_masked = np.where(fc_mask,treecover_data,np.nan).astype('float32')
        th_masked = np.where(fc_mask,th2000_data,np.nan).astype('float32')

        # Discard unused data
        del treecover_data, th2000_data, fc_mask
        gc.collect()

        print('Commencing algorithm for tile %s, %s (%d-%d)' % (coord_suffix[0],coord_suffix[1],start_yr,end_yr))

        # # Estimate AGBD (single processing)
        # grid_num = np.arange(0,len(grids))
        # grid_num = np.arange(19650,19652) # tmp
        # grid_num = np.arange(18626,18628) # tmp
        # res2 = np.array(list(map(gedi_matching_2,grid_num))).astype('float32')
        # return res2

        # Estimate AGBD (multi-processing)
        grid_num = np.arange(0,len(grids))
        with multiprocessing.Pool(processes=n_processes) as pool:
            res2 = np.array(list(pool.imap(gedi_matching_2,grid_num))).astype('float32')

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
                        count=res2.shape[1], # 10 bands
                        dtype='float32',
                        crs='EPSG:4326',
                        transform=transform,
                        compress='lzw') as output_raster:
            output_raster.write(res2[:,0].reshape(200,200,order='F'),1)
            output_raster.write(res2[:,1].reshape(200,200,order='F'),2)
            output_raster.write(res2[:,2].reshape(200,200,order='F'),3)
            output_raster.write(res2[:,3].reshape(200,200,order='F'),4)
            output_raster.write(res2[:,4].reshape(200,200,order='F'),5)
            output_raster.write(res2[:,5].reshape(200,200,order='F'),6)
            output_raster.write(res2[:,6].reshape(200,200,order='F'),7)
            output_raster.write(res2[:,7].reshape(200,200,order='F'),8)
            output_raster.write(res2[:,8].reshape(200,200,order='F'),9)
            output_raster.write(res2[:,9].reshape(200,200,order='F'),10)
            output_raster.write(res2[:,10].reshape(200,200,order='F'),11)

        # print('%s has been written' % os.path.basename(ofp))
        print("--- %s seconds taken for tile %s, %s ---" % (round(time.time() - start_time,2),coord_suffix[0],coord_suffix[1]))

    elif not os.path.exists(f7):
        # create_blank_tiles(tl_coord)
        print('%s, %s is a blank tile' % (coord_suffix))


def carbon_estimate_2_intermediate(tl_coord:tuple,start_yr=2019,end_yr=2023,n_processes=40,conversion='very long lag'):
    '''
    - Same function as above but for intermediate/lag conversion only \n
    - File paths altered \n
    - Use the same gedi_matching_2() function to estimate AGB loss'''

    start_time = time.time()
    global grids, tc_masked, th_masked, xform, f7, coord_suffix
    coord_suffix = coord2suffix(tl_coord[0],tl_coord[1])

    # Conversion type
    if conversion == 'immediate': ctype = '01'
    if conversion == 'short lag': ctype = '02'
    if conversion == 'medium lag': ctype = '03'
    if conversion == 'long lag': ctype = '04'
    if conversion == 'very long lag': ctype = '05'

    # Output file path of results
    output_dir = '../carbon-loss-estimates/full-iteration-08-1/Year_%d_%d/%s' % (start_yr,end_yr,ctype) # change accordingly
    if not os.path.exists(output_dir):
        os.makedirs(output_dir,exist_ok=True)
    ofn = 'Carbon_est_%s_%s.tif' % coord_suffix
    ofp = os.path.join(output_dir,ofn)

    # Check for required files
    f0 = '../FC_mask/03_intermediate_conversion/05_tiles_10d_FCmask_adj_ext_%d_%d_int_%s/Mask_FC_%s_%s.tif' % (start_yr,end_yr,ctype,coord_suffix[0],coord_suffix[1])
    f4 = '../GLAD-data/Treecover2000_ext/Treecover2000_ext_%s_%s.tif' % coord_suffix
    f6 = '../data-processing/grids-5km/Grid_5km_%s_%s.gpkg' % coord_suffix
    f7 = '../GEDI-data/03_L4A_tiled_10deg_filtered2/GEDI_L4A_%s_%s.gpkg' % coord_suffix
    f9 = '../GLAD-data/Treeheight_ext/Treeheight_ext_2000_%s_%s.tif' % coord_suffix # updated 2024-09-29
    required = [f0,f4,f6,f7,f9]

    # Run only if there is (1) GEDI coverage w/ secondary filter applied, and (2) no pre-existing results 
    if os.path.exists(f7) and not os.path.exists(ofp):
        
        print('Calculating %s AGB loss for tile %s %s (epoch %d-%d)...' % (conversion,coord_suffix[0],coord_suffix[1],start_yr,end_yr))
        
        for file in required:
            if not os.path.exists(file):
                raise FileNotFoundError('%s does not exist' % os.path.basename(file))

        # Load required files
        with rasterio.open(f0) as src: # FC mask (cleaned)
            fc_mask = src.read(1)
            xform = src.transform

        with rasterio.open(f4) as src: # Tree cover 2000
            treecover_data = src.read(1)

        with rasterio.open(f9) as src: # Tree height 2000
            th2000_data = src.read(1)

        grids = gpd.read_file(f6)

        # Apply FC mask to tree cover 2000, tree height 2000, for GEDI matching
        tc_masked = np.where(fc_mask,treecover_data,np.nan).astype('float32')
        th_masked = np.where(fc_mask,th2000_data,np.nan).astype('float32')

        # Discard unused data to save memory
        del treecover_data, th2000_data, fc_mask
        gc.collect()

        # # Estimate AGBD (single processing)
        # grid_num = np.arange(0,len(grids))
        # grid_num = np.arange(19650,19652) # tmp
        # grid_num = np.arange(18626,18628) # tmp
        # res2 = np.array(list(map(gedi_matching_2,grid_num))).astype('float32')
        # return res2

        # Estimate AGBD (multi-processing)
        grid_num = np.arange(0,len(grids))
        with multiprocessing.Pool(processes=n_processes) as pool:
            res2 = np.array(list(pool.imap(gedi_matching_2,grid_num))).astype('float32')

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
                        count=res2.shape[1], # 10 bands
                        dtype='float32',
                        crs='EPSG:4326',
                        transform=transform,
                        compress='lzw') as output_raster:
            output_raster.write(res2[:,0].reshape(200,200,order='F'),1)
            output_raster.write(res2[:,1].reshape(200,200,order='F'),2)
            output_raster.write(res2[:,2].reshape(200,200,order='F'),3)
            output_raster.write(res2[:,3].reshape(200,200,order='F'),4)
            output_raster.write(res2[:,4].reshape(200,200,order='F'),5)
            output_raster.write(res2[:,5].reshape(200,200,order='F'),6)
            output_raster.write(res2[:,6].reshape(200,200,order='F'),7)
            output_raster.write(res2[:,7].reshape(200,200,order='F'),8)
            output_raster.write(res2[:,8].reshape(200,200,order='F'),9)
            output_raster.write(res2[:,9].reshape(200,200,order='F'),10)
            output_raster.write(res2[:,10].reshape(200,200,order='F'),11)

        # print('%s has been written' % os.path.basename(ofp))
        print("--- %s seconds taken for tile %s, %s ---" % (round(time.time() - start_time,2),coord_suffix[0],coord_suffix[1]))

    elif not os.path.exists(f7):
        # create_blank_tiles(tl_coord)
        print('%s, %s is a blank tile' % (coord_suffix))

