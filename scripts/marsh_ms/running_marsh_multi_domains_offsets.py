# Lexi (Van Blunk) Fiegelist
# 09/24/2026

# code for running CASCADE for overwash and marsh dynamics
# berm elevation, slopes, and elevations are currently set for Masonboro Island, NC
# other variables set for calibration (2004-2014)


import time
import os
import numpy as np

from cascade.cascade import Cascade

# ---------------------------------- set model parameters ------------------------------------------
# runs = np.arange(57, 71, 1)
runs = [77]
slopes = [0.03] * len(runs)
slopes_str = np.array(slopes).astype(str)
yamls = [3]

rmin_list = [0.3]  # gets applied to the full domain
rmax_list = [0.5]  # gets applied to the full domain

# yamls = [4, 3, 2, "", 5, 4, 3, 2, "", 5, 4, 3, 2, "",]
#
# rmin_list = [0.3,
# 0.3,
# 0.3,
# 0.3,
# 0.4,
# 0.4,
# 0.4,
# 0.4,
# 0.4,
# 0.2,
# 0.2,
# 0.2,
# 0.2,
# 0.2,
#              ]  # gets applied to the full domain
# rmax_list = [0.5, 0.5,
# 0.5,
# 0.5,
# 0.5,
# 0.6,
# 0.6,
# 0.6,
# 0.6,
# 0.6,
# 0.4,
# 0.4,
# 0.4,
# 0.4,
# 0.4,
#              ]  # gets applied to the full domain

# check length of lists
if type(runs) is list:
    if len(runs) != len(slopes) or len(runs) != len(yamls) or len(runs) != len(rmin_list) or len(runs) != len(rmax_list):
        print("input lists are not the same size!")

for c in range(len(runs)):
    # input datadir
    datadir = r"C:\Users\agfig\model\calibration"
    # make the list of dune and interior files
    elev_files = []
    dune_files = []
    # folder that contains the dunes and interior elevations for all domains
    dunes_datadir = r"C:\Users\agfig\model\calibration\dunes_2004_2dunerows_final_flat"
    elev_datadir = r"C:\Users\agfig\model\calibration\domains_2004_2dunerows_final"
    # dunes_datadir = r"C:\Users\agfig\model\calibration\dunes_2004_final_shrubs_v1_berm2pt0"
    # elev_datadir = r"C:\Users\agfig\model\calibration\domains_2004_final_shrubs_v1_berm2pt0"

    # edited parameters per run
    r = runs[c]
    s = slopes[c]
    s_str = slopes_str[c].rsplit(".", 1)[1]
    run_name = "calib_{0}".format(r)
    # overwash_storm = "blank_storms.npy"
    overwash_storm = "storms_berm_2pt0_slope_0pt{0}.npy".format(s_str)
    beach_slope = s
    # calibrations 57-70 are input
    min_dune_r = rmin_list[c]
    max_dune_r = rmax_list[c]
    # yaml
    yaml = yamls[c]

    model_duration = 11  # runs to nt - 1, so this is saying include up to 9 (0-9 = storms 1-10)
    berm_elev = 2.00  # m NAVD88
    MHW = 0.421
    RSLR = 0.0057  # m/yr
    # marsh variables
    suspended_sed_conc_bay = 0.027  # kg/m3
    min_marsh_elev = -0.2  # dam MHW
    mineral_sed_decay_coeff = -0.001
    # keeping as default for now
    bmax = 2500
    # turn on marsh dynamics
    marsh_on = True
    # alongshore transport
    ast = True

    # create the domains: not including end domains in the model (1, 2, 26)
    d_start_num = 3
    d_end_num = 25
    items = d_end_num - d_start_num + 1
    for i in range(d_start_num, d_end_num + 1):
        dune_name = os.path.join(dunes_datadir, 'domain_{0}_dunes_2004.npy'.format(i))
        elev_name = os.path.join(elev_datadir, 'domain_{0}_interior_2004.npy'.format(i))
        dune_files.append(dune_name)
        elev_files.append(elev_name)

    # one list per ib3d domain
    tlp_list = []  # if no thin layer placement

    # change r values per domain
    # NOTE: has to be a list and not an array because numpy array uses type float64 instead of just a float, which raises
    # an error in the load_inputs/set_yaml functions because rmin and rmax are specified as float types in configuration.py

    # # calibration 4
    # min_dune_r = 0.4
    # max_dune_r = 0.6

    # # calibration 29-35
    # min_dune_r = 0.5
    # max_dune_r = 0.7

    # # calibration 36-47, 49-51
    # min_dune_r = 0.3
    # max_dune_r = 0.5

    # # calibration 1, 2, 3, 5, 6, 7, 9
    # min_dune_r = [0.25,
    # 0.25,
    # 0.25,
    # 0.25,
    # 0.05,
    # 0.05,
    # 0.05,
    # 0.05,
    # 0.05,
    # 0.05,
    # 0.05,
    # 0.05,
    # 0.05,
    # 0.05,
    # 0.05,
    # 0.05,
    # 0.05,
    # 0.05,
    # 0.10,
    # 0.10,
    # 0.10,
    # 0.10,
    # 0.10]
    # max_dune_r = [0.45,
    # 0.45,
    # 0.45,
    # 0.45,
    # 0.35,
    # 0.35,
    # 0.35,
    # 0.35,
    # 0.35,
    # 0.35,
    # 0.35,
    # 0.35,
    # 0.35,
    # 0.35,
    # 0.35,
    # 0.35,
    # 0.35,
    # 0.35,
    # 0.40,
    # 0.40,
    # 0.40,
    # 0.40,
    # 0.40]

    # calibration 8
    # min_dune_r = [0.4,
    # 0.4,
    # 0.4,
    # 0.4,
    # 0.25,
    # 0.25,
    # 0.25,
    # 0.25,
    # 0.25,
    # 0.25,
    # 0.25,
    # 0.25,
    # 0.25,
    # 0.25,
    # 0.25,
    # 0.25,
    # 0.25,
    # 0.25,
    # 0.3,
    # 0.3,
    # 0.3,
    # 0.3,
    # 0.3]
    # max_dune_r = [0.6,
    # 0.6,
    # 0.6,
    # 0.6,
    # 0.55,
    # 0.55,
    # 0.55,
    # 0.55,
    # 0.55,
    # 0.55,
    # 0.55,
    # 0.55,
    # 0.55,
    # 0.55,
    # 0.55,
    # 0.55,
    # 0.55,
    # 0.55,
    # 0.6,
    # 0.6,
    # 0.6,
    # 0.6,
    # 0.6]

    # # calibration 55, 56
    # min_dune_r = [0.45,
    # 0.45,
    # 0.45,
    # 0.45,
    # 0.45,
    # 0.45,
    # 0.45,
    # 0.45,
    # 0.45,
    # 0.45,
    # 0.45,
    # 0.45,
    # 0.45,
    # 0.45,
    # 0.45,
    # 0.45,
    # 0.45,
    # 0.45,
    # 0.45,
    # 0.45,
    # 0.3,
    # 0.3,
    # 0.3]
    # # max_dune_r = 0.5
    # max_dune_r = [0.58,
    # 0.58,
    # 0.58,
    # 0.58,
    # 0.58,
    # 0.58,
    # 0.58,
    # 0.58,
    # 0.58,
    # 0.58,
    # 0.58,
    # 0.58,
    # 0.58,
    # 0.58,
    # 0.58,
    # 0.58,
    # 0.58,
    # 0.58,
    # 0.58,
    # 0.58,
    # 0.5,
    # 0.5,
    # 0.5]


    # save to results folder
    save_dir = r"C:\Users\agfig\model\calibration\results"
    # create the folder if it does not already exist
    if not os.path.exists(save_dir):
        os.makedirs(save_dir)

    # offsets
    # Units: CSV is in meters, DO NOT CONVERT TO DECAMETERS
    # processing script already includes only the domains I wanted to include in cascade (3-25)
    # and they are currently ordered 3 first, 25 last
    offsets_file = r"C:\Users\agfig\model\calibration\offsets\coastsat_2003_test\Island_CoastSat_Offsets_2003_PADDED_63_hermite_bridge.csv"
    offsets = np.loadtxt(offsets_file, skiprows=1, delimiter=',')
    print(f"✓ Loaded dune offsets: {len(offsets)} domains")
    print(f"  Range: {np.min(offsets):.1f} to {np.max(offsets):.1f} m")

    # account for buffers
    if len(offsets) > len(elev_files):
        n_buffers = len(offsets) - len(elev_files)
        # use an arbitrary domain for the buffers
        buffer_elev_list = [elev_files[0]] * int((n_buffers / 2))
        buffer_dunes_list = [dune_files[0]] * int((n_buffers / 2))
        # add to front and back of existing list
        elev_files = buffer_elev_list + elev_files + buffer_elev_list
        dune_files = buffer_dunes_list + dune_files + buffer_dunes_list
        # same for the dune growth rates!
        if type(min_dune_r) is list:
            buffer_r = [0] * int((n_buffers / 2))
            min_dune_r = buffer_r + min_dune_r + buffer_r
        if type(max_dune_r) is list:
            buffer_r = [0] * int((n_buffers / 2))
            max_dune_r = buffer_r + max_dune_r + buffer_r
        items = len(elev_files)

    # --------------------------------- running overwash scenario for 1 storm --------------------------------------
    # need to load the domains in left-right based on the orientation of ocean on top
    # reverse the domain list and everything related to the domains
    elev_files.reverse()
    dune_files.reverse()
    if type(min_dune_r) is list:
        min_dune_r.reverse()
    if type(max_dune_r) is list:
        max_dune_r.reverse()
    offsets = np.flip(offsets)
    tlp_list.reverse()

    # initialize class
    cascade_marsh = Cascade(
        datadir,
        name=run_name,
        elevation_file=elev_files,
        dune_file=dune_files,
        parameter_file="marsh{0}-default-parameters.yaml".format(yaml),
        storm_file=overwash_storm,
        num_cores=1,  # cascade can run in parallel, can never specify more cores than that
        roadway_management_module=False,
        alongshore_transport_module=ast,
        beach_nourishment_module=False,
        community_economics_module=False,
        outwash_module=False,
        marsh_module=marsh_on,
        alongshore_section_count=items,
        time_step_count=model_duration,
        wave_height=1,  # ---------- for BRIE and Barrier3D --------------- #
        wave_period=7,
        wave_asymmetry=0.8,
        wave_angle_high_fraction=0.2,
        bay_depth=3.0,
        s_background=0.001,
        berm_elevation=berm_elev,
        MHW=MHW,
        beta=beach_slope,
        sea_level_rise_rate=RSLR,
        sea_level_rise_constant=True,
        background_erosion=0.0,
        min_dune_growth_rate=min_dune_r,
        max_dune_growth_rate=max_dune_r,
        # --------------- marsh dynamics -----------------------------------
        SSCb=suspended_sed_conc_bay,
        organic_content_bay=0,
        numiterations=500,
        tidal_period=12.5,
        settling_velocity=0.05 * 10 ** (-3),
        max_biomass=bmax,
        min_depth_veg_growth=0,
        density_organic_matter=85,
        density_sediment=2000,
        max_depth_decomp=0.4,
        decomp_coeff=0.1,
        min_elev_marsh=min_marsh_elev,
        max_elev_marsh=0,
        tidal_amplitude=0.7,
        accretion_method=2,
        enable_thin_layer_placement=False,
        thin_layer_placement_years=tlp_list,
        min_thin_layer_placement_elev=0.1,
        max_thin_layer_placement_elev=0.1,
        mineral_deposition_coeff=mineral_sed_decay_coeff,
        # ---------- offsets ----------- #
        enable_shoreline_offset=True,
        shoreline_offset=offsets,
        # --------------- dredge------------------
        dredge_on=False
    )

    # run the time loop/update function
    t0 = time.time()

    for time_step in range(1, cascade_marsh._nt):
        print("\r", "Time Step: ", time_step, end="")
        cascade_marsh.update()
        if cascade_marsh.b3d_break:
            break

    t1 = time.time()
    t_total_seconds = t1 - t0
    t_total_minutes = t_total_seconds / 60
    t_total_hours = t_total_seconds / 3600

    # save variables
    cascade_marsh.save(save_dir)
    print("  --Finished calibration run ", r, end="\n")