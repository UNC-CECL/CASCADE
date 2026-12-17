# Lexi (Van Blunk) Fiegelist
# Sept. 24, 2026
# use the plotter functions to create figures for analysis

import os
import numpy as np
import pandas as pd
from cascade.tools.plotters import (
    plot_ElevAnimation_CASCADE,
)
from tools.lexi_plotters import (
    plot_dune_domain,
    plot_overwash_flux,
    compare_modeled_observed_domains,
    plot_linear_dune_dif,
    plot_shoreline_all_domains,
    plot_shoreline_change_all_domains,
    plot_avg_increase_marsh_elev,
    plot_percent_organic_mineral_accretion,
    plot_percent_marsh,
    plot_marsh_elev_change_per_domain,
    plot_beach_widths,
    plot_and_save_every_shoreline_year,
    )

# choose whether to plot and save the cascade animations since it is automatic
# the other plots just produce and output on screen
# plot_and_save_elev_anim = True
# plot_dunes = True
# plot_overwash = True
# plot_domain_comparison = True
# plot_linear_dune = True
# plot_shoreline = True
# plot_shoreline_change = True
# plot_marsh_elev_change = True
# plot_accretion_percent = True
# plot_marsh_percent = True
# plot_beach = True
plot_shoreline_years = True
# plot_marsh_changes_per_domain = True

plot_and_save_elev_anim = False
plot_dunes = False
plot_overwash = False
plot_domain_comparison = False
plot_linear_dune = False
plot_shoreline = False
plot_shoreline_change = False
plot_marsh_elev_change = False
plot_accretion_percent = False
plot_marsh_percent = False
plot_beach = False
plot_marsh_changes_per_domain = False

# model results
datadir = r"C:\Users\agfig\model\calibration"
# runs = np.arange(57, 71, 1)
runs = [77]
for r in runs:
    run_name = "calib_{0}".format(r)
    file = os.path.join(datadir, "results", "{0}.npz".format(run_name))
    calib = np.load(file, allow_pickle=True)["cascade"][0]
    calib_b3d = calib.barrier3d  # all domains
    calib_tmax = calib.barrier3d[0].TMAX  # since the whole model stops when one domain drowns,
    # all domains should have the same TMAX

    # 2014 datadir for comparison to observed results
    dunes_2014_datadir = r"C:\Users\agfig\model\calibration\dunes_2014_2dunerows_final"
    elev_2014_datadir = r"C:\Users\agfig\model\calibration\domains_2014_2dunerows_final"
    # dunes_2014_datadir = r"C:\Users\agfig\model\calibration\dunes_2014_final_berm2pt0"
    # elev_2014_datadir = r"C:\Users\agfig\model\calibration\domains_2014_final_berm2pt0"

    # domains
    d_start_num = 3
    d_end_num = 25
    items = d_end_num - d_start_num + 1
    # make the list of dune and interior files
    elev_files = []
    dune_files = []
    # load them in reverse order since that is how we modeled them and ib3d[0] corresponds to domain 25
    for i in range(d_end_num, d_start_num-1, -1):
        dune_name = os.path.join(dunes_2014_datadir, 'domain_{0}_dunes_2014.npy'.format(i))  # decameters
        elev_name = os.path.join(elev_2014_datadir, 'domain_{0}_interior_2014.npy'.format(i))  # decameters above berm
        dune_files.append(dune_name)
        elev_files.append(elev_name)

    # coastsat data for comparison: listed by GIS domain, so need to convert to iB3D domain
    startyear = 2004
    endyear = 2014
    coastsat_df = pd.read_csv(
        r"C:\Users\agfig\OneDrive - University of North Carolina at Chapel Hill\UNC\data\CoastSat\step2_output\endpoint_per_zone_{0}_{1}.csv".format(
            startyear,
            endyear)
    )
    coastsat_df = coastsat_df[(coastsat_df["zone_id"]>=d_start_num)&(coastsat_df["zone_id"]<=d_end_num)]
    coastsat_xs_change = coastsat_df["mean_change_m"].values
    # reverse the order since ib3d[0] corresponds to domain 25
    coastsat_xs_change = np.flip(coastsat_xs_change)

    # check for buffer domains
    if len(calib_b3d) > len(elev_files):
        start_real_domain = int((len(calib_b3d) - len(elev_files)) / 2)
        end_real_domain = int(start_real_domain + len(elev_files))
        calib_b3d = calib_b3d[start_real_domain:end_real_domain]
        buffer_labels = np.arange(1, start_real_domain+1).astype("str")
        buffer_labels = buffer_labels + ["b"]
        domain_labels = np.arange(start_real_domain, end_real_domain) - start_real_domain
        domain_buffer_labels = np.concatenate([buffer_labels, domain_labels, buffer_labels])
    else:
        start_real_domain = 0
        end_real_domain = len(calib_b3d)
        domain_buffer_labels=[]

    # ---------------------------------------------------------------------------------------------------------------------
    # ------------------------ PLOTS --------------------------------
    # ---------------------------------------------------------------------------------------------------------------------
    # plot domains as a full island with offsets and save as gif
    if plot_and_save_elev_anim:
        plot_ElevAnimation_CASCADE(
            cascade=calib,
            directory=r"C:\Users\agfig\model\calibration\results",
            TMAX_MGMT=0,
            name="{0}_inverted".format(run_name),
            TMAX_SIM=calib_tmax,
            ny=len(calib.barrier3d),
            beach_management_ny=None,  # list of bool the length of ny, or None for all False
            roadway_management_ny=None,
            # y_lim=(0, 300),
            y_lim=(0, 400),
            z_lim=5,
            fig_size=(25, 5),
            fig_eps=False,
            km_on=True,
            flip_domain=False,
            invert_y=True
            )

    if plot_dunes:
        # plot the dune domain over time
        dune_fig = plot_dune_domain(
            b3d=calib_b3d,
            TMAX=calib_tmax,
            savedir = r"C:\Users\agfig\model\calibration\results\{0}".format(run_name),
            calib_name=run_name
        )


    if plot_overwash:
        overwash = plot_overwash_flux(
            cascade_b3d=calib_b3d,
            save_dir=r"C:\Users\agfig\model\calibration\results\{0}".format(run_name),
            figsize=[15, 8],
            calib_name=run_name
        )

    if plot_domain_comparison:
        compare_modeled_observed_domains(
            cascade_b3d=calib_b3d,
            save_dir=r"C:\Users\agfig\model\calibration\results\{0}\domain_comparison".format(run_name),
            observed_domains=elev_files,
            observed_dunes_list=dune_files,
            min_z=-3,
            max_z=5,
            figsize=[15, 8]
        )

    if plot_linear_dune:
        plot_linear_dune_dif(
            cascade_b3d=calib_b3d,
            save_dir=r"C:\Users\agfig\model\calibration\results\{0}\dune_differences".format(run_name),
            observed_dunes_list=dune_files,
            min_z=-5,
            max_z=5,
            figsize=[15, 5],
            calib_name=run_name
    )

    if plot_shoreline:
        plot_shoreline_all_domains(
            cascade=calib,
            years=[0,5,10],
            save_dir=r"C:\Users\agfig\model\calibration\results\{0}".format(run_name),
            figsize=[16, 8],
            ylims=[-2200, -1600],
            calib_name=run_name,
            start_domain=start_real_domain,
            end_domain=end_real_domain,
            buffer_labels=domain_buffer_labels,
            ylims_buf=[-2200, 0]
        )

    if plot_shoreline_change:
        plot_shoreline_change_all_domains(
            cascade=calib,
            years=[0,-1],
            coastsat=coastsat_xs_change,
            save_dir=r"C:\Users\agfig\model\calibration\results\{0}".format(run_name),
            title="{2} \n {0} to {1}".format(startyear, endyear, run_name),
            figsize=[16,8],
            seaward_pos=True,
            ylims=[-75, 75],
            start_domain=start_real_domain,
            end_domain=end_real_domain,
        )

    if plot_marsh_elev_change:
        plot_avg_increase_marsh_elev(
            cascade=calib,
            save_dir=r"C:\Users\agfig\model\calibration\results\{0}".format(run_name),
            target_elev_change=0.05,
            calib_name=run_name,
            start_domain=start_real_domain,
            end_domain=end_real_domain,
        )

    if plot_accretion_percent:
        plot_percent_organic_mineral_accretion(
            cascade=calib,
            save_dir=r"C:\Users\agfig\model\calibration\results\{0}\accretion_percents".format(run_name),
            start_domain=start_real_domain,
            end_domain=end_real_domain,
        )

    if plot_marsh_percent:
        plot_percent_marsh(
            cascade=calib,
            save_dir=r"C:\Users\agfig\model\calibration\results\{0}".format(run_name),
            calib_name=run_name,
            start_domain=start_real_domain,
            end_domain=end_real_domain,
        )

    if plot_marsh_changes_per_domain:
        plot_marsh_elev_change_per_domain(
                cascade=calib,
                save_dir=r"C:\Users\agfig\model\calibration\results\{0}\marsh_dynamics".format(run_name),
                start_domain=start_real_domain,
                end_domain=end_real_domain,
        )
    if plot_beach:
        plot_beach_widths(
            cascade=calib,
            save_dir=r"C:\Users\agfig\model\calibration\results\{0}".format(run_name),
            start_domain=start_real_domain,
            end_domain=end_real_domain,
            figsize=[12, 5],
        )

    if plot_shoreline_years:
        plot_and_save_every_shoreline_year(
            cascade=calib,
            save_dir=r"C:\Users\agfig\model\calibration\results\{0}\shorelines".format(run_name),
            start_domain=start_real_domain,
            end_domain=end_real_domain,
            figsize=[16, 8],
            seaward_pos=True,
            ylims=[-2200, -1600],
            calib_name=run_name,
        )