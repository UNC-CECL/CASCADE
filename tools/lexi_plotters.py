# plotting functions for
#
# ~******* CASCADE ********~
#
"""----------------------------------------------------
Copyright (C) 2022 Katherine Anarde
----------------------------------------------------"""

import os
from matplotlib.lines import Line2D

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import colormaps
import imageio.v2 as iio
from scipy.spatial.transform import rotation

# adapted from cascade.tools plotters
def plot_dune_domain(
        b3d,
        TMAX,
        savedir,
        calib_name="",
):
    """
    :param b3d: a list containing BMI objects from cascade
    :param TMAX: the last time index for plotting
    :return: dune figure

    Dune Height Over Time for CASCADE

    """
    DuneCrest = []
    Dmax = []

    for iB3D in range(len(b3d)):
        sub_domain = b3d[iB3D]._DuneDomain[0:TMAX, :, :]
        DuneCrest.append(sub_domain.max(axis=2))
        Dmax.append(b3d[iB3D]._Dmax)

    DuneCrest = np.hstack(DuneCrest).astype(float)
    Dmax = np.max(Dmax)

    duneFig = plt.figure(figsize=(14, 8))
    plt.rcParams.update({"font.size": 13})
    ax = duneFig.add_subplot(111)
    mat = ax.matshow(
        (DuneCrest) * 10,
        origin="lower",
        cmap="bwr",
        aspect="auto",
        vmin=0,
        vmax=Dmax * 10,
    )
    ax.xaxis.set_ticks_position("bottom")  # analysis:ignore
    # ax.xaxis.set_ticks_position("bottom")  # analysis:ignore
    cbar = duneFig.colorbar(mat)
    cbar.set_label('Dune Height Above Berm Elevation (m)', rotation=270, labelpad=20)
    plt.xlabel("iB3D Domain")
    plt.ylabel("Year")
    plt.title("Dune Height (m) {0}".format(calib_name))
    # make xticks correspond to center of domains
    len_per_domain = int(np.shape(DuneCrest)[1]/len(b3d))
    total_len = int(np.shape(DuneCrest)[1])
    start_center = len_per_domain/2
    xticks = np.arange(start_center, total_len, len_per_domain)
    xtick_labels = np.arange(0,len(b3d))
    plt.xticks(xticks, xtick_labels)
    duneFig.tight_layout()

    if not os.path.exists(savedir):
        os.makedirs(savedir)
    duneFig.savefig(os.path.join(savedir, "dunes.png"))
    plt.close(duneFig)

# new from Lexi
def plot_overwash_flux(
        cascade_b3d,
        save_dir,
        figsize=[10,8],
        calib_name=""
):
    """
    plots overwash along all domains on one figure
    :param cascade_b3d:
    :param save_dir:
    :param figsize:
    :return:
    """
    # plot parameters
    plt.rcParams["font.size"] = 12
    plt.ioff()

    # create the save folder if it does not already exist
    if not os.path.exists(save_dir):
        os.makedirs(save_dir)

    # tmax is same for all
    tmax = cascade_b3d[0].TMAX
    blues_cmap = colormaps['Blues']
    blues = blues_cmap(np.linspace(0.2, 1, tmax))  # n evenly spaced colors
    markers = list(Line2D.markers.keys())

    # loop through each ib3d and add the overwash flux to an array
    ib3ds = len(cascade_b3d)
    all_overwash = np.zeros([ib3ds,tmax])  # nrows = ib3ds, ncols = nyears
    for i in range(ib3ds):
        overwash = cascade_b3d[i].QowTS  # m^3/m, average for the domain for all model years
        all_overwash[i] = overwash

    # plot each column, which corresponds to a year and has one value per domain
    fig1 = plt.figure(figsize=figsize)
    ax1 = fig1.add_subplot(111)  # rows, cols, plot number
    xlabel = "iB3D domain"
    ylabel = "Overwash Flux (m^3/m)"
    for y in range(tmax):
        ax1.plot(all_overwash[:,y], c=blues[y], marker=markers[y], label="year {0}".format(y))
    # other plot features
    ax1.legend(loc="upper right")
    ax1.set_ylabel(ylabel)
    ax1.set_xlabel(xlabel)
    ax1.set_xticks(np.arange(0,ib3ds,1))
    ax1.set_xlim(-0.5,ib3ds-0.5)
    ax1.set_ylim(0,100)
    ax1.set_title("{0}".format(calib_name))
    # save the figure
    fig1.tight_layout()
    fig1.savefig(os.path.join(save_dir, "overwash.png"))
    plt.close(fig1)

    return all_overwash


def compare_modeled_observed_domains(
        cascade_b3d,
        save_dir,
        observed_domains,
        observed_dunes_list,
        min_z,
        max_z,
        figsize=[15, 8]
):
    # plot parameters
    plt.rcParams["font.size"] = 12
    plt.ioff()

    # create the save folder if it does not already exist
    if not os.path.exists(save_dir):
        os.makedirs(save_dir)

    # loop through each domain and plot the first and last model year, plus observed year
    ib3ds = len(cascade_b3d)

    for i in range(ib3ds):
        # make 1 plot per domain and save it after
        fig1 = plt.figure(figsize=figsize)
        # create and format the plot
        xlabel = "alongshore distance (dam)"
        ylabel = "cross-shore distance (dam)"
        minz = min_z
        maxz = max_z

        # interiors in decameters
        first_model_year = cascade_b3d[i].DomainTS[0]  # initial domain
        last_model_year = cascade_b3d[i].DomainTS[-1]  # last model year
        observed = np.load(observed_domains[i]) # observed

        # dunes in decameters above berm elevation
        first_model_year_dunes = cascade_b3d[i].DuneDomain[0]  # initial domain
        last_model_year_dunes = cascade_b3d[i].DuneDomain[-1]  # last model year
        observed_dunes = np.load(observed_dunes_list[i])  # observed

        # berm elev
        berm_elev = cascade_b3d[i].BermEl  # dam MHW

        # TMAX
        tmax = cascade_b3d[i].TMAX

        # convert domains into m MHW
        first_model_year = first_model_year * 10
        last_model_year = last_model_year * 10
        observed = observed * 10
        first_model_year_dunes = (first_model_year_dunes + berm_elev) * 10
        last_model_year_dunes = (last_model_year_dunes + berm_elev) * 10
        observed_dunes = (observed_dunes + berm_elev) * 10

        # flip dunes
        first_model_year_dunes = np.transpose(first_model_year_dunes)
        last_model_year_dunes = np.transpose(last_model_year_dunes)
        observed_dunes = np.transpose(observed_dunes)

        # ---------------- plotting the domains --------------------------------
        n_plots = 3

        # model year 1 domain
        ax1 = fig1.add_subplot(1, n_plots, 1)  # rows, cols, plot number
        mat1 = ax1.matshow(
            np.vstack((first_model_year_dunes, first_model_year)),
            cmap="terrain",
            vmin=minz,
            vmax=maxz,
        )
        cbar = fig1.colorbar(mat1)
        cbar.set_label('m MHW', rotation=270, labelpad=10)
        ax1.set_title("model year 0")
        ax1.set_ylabel(ylabel)
        ax1.set_xlabel(xlabel)
        plt.gca().xaxis.tick_bottom()

        # last model year domain
        ax2 = fig1.add_subplot(1, n_plots, 2)  # rows, cols, plot number
        mat1 = ax2.matshow(
            np.vstack((last_model_year_dunes, last_model_year)),
            cmap="terrain",
            vmin=minz,
            vmax=maxz,
        )
        cbar = fig1.colorbar(mat1)
        cbar.set_label('m MHW', rotation=270, labelpad=10)
        ax2.set_title("model year {0}".format(tmax-1))
        ax2.set_ylabel(ylabel)
        ax2.set_xlabel(xlabel)
        plt.gca().xaxis.tick_bottom()

        # observed results
        ax3 = fig1.add_subplot(1, n_plots, 3)  # rows, cols, plot number
        mat1 = ax3.matshow(
            np.vstack((observed_dunes, observed)),
            cmap="terrain",
            vmin=minz,
            vmax=maxz,
        )
        cbar = fig1.colorbar(mat1)
        cbar.set_label('m MHW', rotation=270, labelpad=10)
        ax3.set_title("observed".format(tmax))
        ax3.set_ylabel(ylabel)
        ax3.set_xlabel(xlabel)
        plt.gca().xaxis.tick_bottom()

        # once all years are plotted, save the figure
        fig1.suptitle("iB3D {0}".format(i))
        fig1.tight_layout()
        fig1.savefig(os.path.join(save_dir, "iB3D_{0}.png".format(i)))
        plt.close(fig1)

    print("finished. saved {0} figures to {1}".format(ib3ds, save_dir))

def plot_linear_dune_dif(
        cascade_b3d,
        save_dir,
        observed_dunes_list,
        min_z,
        max_z,
        figsize=[15, 8],
        calib_name=""
):
    # plot parameters
    plt.rcParams["font.size"] = 12
    plt.ioff()

    # create the save folder if it does not already exist
    if not os.path.exists(save_dir):
        os.makedirs(save_dir)

    # loop through each domain and plot the first and last model year, plus observed year
    ib3ds = len(cascade_b3d)
    # berm_elev = cascade_b3d[0].BermEl  # dam MHW (all domains have the same value)
    # berm_elev_m = berm_elev * 10  # m MHW


    # intialize the arrays for tracking over the entire island
    modeled_dif_island = []
    observed_dif_island = []
    modeled_final_dunes_island = []
    observed_final_dunes_island = []

    # make individual domain plots and one showing all domains
    for i in range(ib3ds):
        # make 1 plot per domain and save it after
        fig1 = plt.figure(figsize=figsize)
        # create and format the plot
        xlabel = "alongshore distance (dam)"
        ylabel = "change in dune height (m)"
        minz = min_z
        maxz = max_z

        # dunes in decameters above berm elevation
        first_model_year_dunes = cascade_b3d[i].DuneDomain[0]  # initial conditions
        last_model_year_dunes = cascade_b3d[i].DuneDomain[-1]  # last model year
        observed_dunes = np.load(observed_dunes_list[i])  # observed

        # convert into m
        first_model_year_dunes = first_model_year_dunes * 10
        last_model_year_dunes = last_model_year_dunes * 10
        observed_dunes = observed_dunes * 10

        # only use the crests
        first_model_year_dunes = np.max(first_model_year_dunes, axis=1)
        last_model_year_dunes = np.max(last_model_year_dunes, axis=1)
        if len(np.shape(observed_dunes)) == 2:
            observed_dunes = np.max(observed_dunes, axis=1)
        modeled_final_dunes_island.append(last_model_year_dunes)  # m above berm
        observed_final_dunes_island.append(observed_dunes)  # m above berm

        # differences
        modeled_dif = last_model_year_dunes - first_model_year_dunes
        observed_dif = observed_dunes - first_model_year_dunes
        modeled_dif_island.append(modeled_dif)
        observed_dif_island.append(observed_dif)


        # ---------------- plotting the dunes --------------------------------

        # model year 1 domain
        ax1 = fig1.add_subplot(1, 1, 1)  # rows, cols, plot number
        ax1.plot(modeled_dif, label="modeled")
        ax1.plot(observed_dif, label="observed")
        ax1.axhline(0, c="black", ls="dashed")
        ax1.set_ylabel(ylabel)
        ax1.set_xlabel(xlabel)
        ax1.set_ylim(minz, maxz)
        ax1.set_xlim(0, len(modeled_dif)-1)
        ax1.legend(loc="upper right")


        # once all years are plotted, save the figure
        fig1.suptitle("iB3D {0}".format(i))
        fig1.tight_layout()
        fig1.savefig(os.path.join(save_dir, "iB3D_{0}.png".format(i)))
        plt.close(fig1)


    # plot the full changes
    modeled_dif_island = np.concatenate(modeled_dif_island)
    observed_dif_island = np.concatenate(observed_dif_island)
    fig2 = plt.figure(figsize=figsize)
    ax1 = fig2.add_subplot(1, 1, 1)
    ax1.plot(modeled_dif_island, label="modeled")
    ax1.plot(observed_dif_island, label="observed")
    ax1.axhline(0, c="black", ls="dashed")
    ax1.set_ylabel(ylabel)
    ax1.set_xlabel("alongshore distance, north to south (dam)")
    ax1.set_ylim(minz, maxz)
    ax1.set_xlim(0, len(modeled_dif_island))
    ax1.legend(loc="upper right")
    # plot domain edges as vertical lines
    domain_len_dam = len(modeled_dif)
    domain_edges = np.arange(0,len(modeled_dif_island)+domain_len_dam,domain_len_dam)
    plt.vlines(domain_edges, ymin=minz, ymax=maxz, colors="black", ls="dotted", linewidth=0.5)
    # plot domain labels as text at the top of the figure, halfway between the domain limits
    start_text = domain_len_dam / 2  # first label at 25 dam
    end_text = (ib3ds+1)*domain_len_dam - start_text
    text_pos = np.arange(start_text, end_text, domain_len_dam)
    d_text = 0  # ib3d domain
    for t in range(len(text_pos)):
        plt.text(x=text_pos[t], y=minz+0.5, s="{0}".format(d_text), va="center", ha="center")
        d_text += 1

    # once all years are plotted, save the figure
    fig2.suptitle("difference in dune heights {0}".format(calib_name))
    fig2.tight_layout()
    fig2.savefig(os.path.join(save_dir, "dune_height_dif_island.png"))
    plt.close(fig2)

    # figure 3: final dune elevations
    # plot the full changes
    modeled_final_dunes_island = np.concatenate(modeled_final_dunes_island)
    observed_final_dunes_island = np.concatenate(observed_final_dunes_island)
    fig3 = plt.figure(figsize=figsize)
    ax1 = fig3.add_subplot(1, 1, 1)
    ax1.plot(modeled_final_dunes_island, label="modeled")
    ax1.plot(observed_final_dunes_island, label="observed")
    ax1.axhline(0, c="black", ls="dashed")
    ax1.set_ylabel("dune height above berm (m)")
    ax1.set_xlabel("iB3D Domain (north to south)")
    ax1.set_ylim(-0.5, maxz)
    ax1.set_xlim(0, len(modeled_dif_island))
    ax1.legend(loc="upper right")
    # plot domain edges as vertical lines
    plt.vlines(domain_edges, ymin=-0.5, ymax=maxz, colors="black", ls="dotted", linewidth=0.5)
    # plot domain labels as text at the top of the figure, halfway between the domain limits
    start_text = domain_len_dam / 2  # first label at 25 dam
    end_text = (ib3ds+1)*domain_len_dam - start_text
    text_pos = np.arange(start_text, end_text, domain_len_dam)
    ax1.set_xticks(ticks=text_pos, labels=np.arange(0, ib3ds))

    # once all years are plotted, save the figure
    fig3.suptitle("final dune heights {0}".format(calib_name))
    fig3.tight_layout()
    fig3.savefig(os.path.join(save_dir, "dune_height_final_island.png"))
    plt.close(fig3)

    print("finished. saved {0} figures to {1}".format(ib3ds, save_dir))

    # # save numpy arrays for comparison
    # np.save(os.path.join(save_dir, "dune_height_dif_island"), observed_dif_island)


def plot_shoreline_all_domains(
        cascade,
        years,
        save_dir,
        start_domain,
        end_domain,
        figsize=[10,4],
        seaward_pos=True,
        ylims=False,
        calib_name="",
        buffer_labels=[],
        ylims_buf=False
):
    """
    :param cascade: cascade class loaded from the output npz file
    :param years: list of the year(s) you want to plot
    :param figsize: size of the figure
    :param seaward_pos: if True, an increase in shoreline position
        corresponds to seaward movement of the barrier
    :param ylims: ylims of the figure, optional
    :return: fig

    Shoreline positions for a model year over each domain

    """
    # create the save folder if it does not already exist
    if not os.path.exists(save_dir):
        os.makedirs(save_dir)

    plt.rcParams["font.size"] = 16

    # always plot the real ib3d domains
    n_domains = end_domain - start_domain
    fig1 = plt.figure(figsize=figsize)
    for year in years:
        shorelines = []
        # group all domains from the same year in one list
        for iB3D in range(start_domain, end_domain):
            b3d = cascade.barrier3d[iB3D]
            if seaward_pos:
                x_s = b3d.x_s_TS[year] * -10  # in b3d, shorelines are in dam
                ylab = "Shoreline Position (m) \n <--- landward || seaward --->"
            else:
                x_s = b3d.x_s_TS[year] * 10  # in b3d, shorelines are in dam
                ylab = "Shoreline Position (m) \n <--- seaward || landward --->"
            shorelines.append(x_s)  # all shorelines per domain
        plt.plot(shorelines, marker='o', markersize=4, label="year {0}".format(year))
    plt.ylabel(ylab)
    plt.xlabel("iB3D Domain")
    plt.title(calib_name)
    if ylims:
        plt.ylim(ylims)
    plt.xlim(-0.5, n_domains - 0.5)
    xlabels = np.arange(0, n_domains)
    plt.xticks(xlabels, labels=xlabels)
    plt.legend()
    fig1.tight_layout()
    fig1.savefig(os.path.join(save_dir, "shorelines_all_domains.png"))
    plt.close()

    # also plot the buffers if they are present
    if start_domain != 0:
        length = figsize[0]
        width = figsize[1]
        fig2 = plt.figure(figsize=[length*1.5, width])
        for year in years:
            shorelines = []
            # group all domains from the same year in one list
            for iB3D in range(cascade._ny):
                b3d = cascade.barrier3d[iB3D]
                if seaward_pos:
                    x_s = b3d.x_s_TS[year] * -10  # in b3d, shorelines are in dam
                    ylab = "Shoreline Position (m) \n <--- landward || seaward --->"
                else:
                    x_s = b3d.x_s_TS[year] * 10  # in b3d, shorelines are in dam
                    ylab = "Shoreline Position (m) \n <--- seaward || landward --->"
                shorelines.append(x_s)  # all shorelines per domain
            plt.plot(shorelines, marker='o', markersize=4, label="year {0}".format(year))
        plt.ylabel(ylab)
        plt.xlabel("iB3D Domain")
        # add vertical lines at the start and end of the real domains
        plt.axvline(x=start_domain, color="grey", lw=0.5)
        plt.axvline(x=end_domain-1, color="grey", lw=0.5)
        # relabel the x-axis based on which are buffer domains
        if len(buffer_labels)>0:
            plt.xticks(np.arange(0,cascade._ny), labels=buffer_labels, rotation=45)
        # limit the x and y axes
        if ylims_buf:
            plt.ylim(ylims_buf)
        plt.xlim(-0.5,cascade._ny-0.5)
        plt.title(calib_name)
        plt.legend()
        fig2.tight_layout()
        fig2.savefig(os.path.join(save_dir, "shorelines_all_domains_buffers.png"))
        plt.close()

def plot_shoreline_change_all_domains(
        cascade,
        years,
        coastsat,
        save_dir,
        title,
        start_domain,
        end_domain,
        figsize=[10,4],
        seaward_pos=True,
        ylims=False,
):
    """
    :param cascade: cascade class loaded from the output npz file
    :param years: list of two model years to use for calculating the difference
    :param coastsat: list of observed change (in same orientation as iB3D domains)
    :param ylims: ylims of the figure, optional
    :return: fig

    Shoreline positions for a model year over each domain

    """
    # create the save folder if it does not already exist
    if not os.path.exists(save_dir):
        os.makedirs(save_dir)

    plt.rcParams["font.size"] = 16
    n_domains = end_domain - start_domain
    fig1 = plt.figure(figsize=figsize)
    shoreline_change = []
    year1 = years[0]
    year2 = years[1]
    # group all domains in one list
    for iB3D in range(start_domain, end_domain):
        b3d = cascade.barrier3d[iB3D]
        xs1 = b3d.x_s_TS[year1] * 10  # in b3d, shorelines are in dam
        xs2 = b3d.x_s_TS[year2] * 10
        # in b3d, shorelines are positive as they move landward, but coastsat uses the opposite sign
        if seaward_pos:
            dif = xs1 - xs2
        else:
            dif = xs2 - xs1
        shoreline_change.append(dif)  # all shorelines per domain
    # plot the modeled and observed data
    plt.plot(shoreline_change, marker='o', markersize=4, label="modeled")
    plt.plot(coastsat, marker='o', markersize=4, label="observed")
    plt.ylabel("Change in Shoreline Position (m) \n <--- landward || seaward --->")
    plt.xlabel("iB3D Domain")
    plt.axhline(y=0,color="grey", linewidth=0.5)
    if ylims:
        plt.ylim(ylims)
    plt.xlim(-0.5, n_domains - 0.5)
    xlabels = np.arange(0, n_domains)
    plt.xticks(xlabels, labels=xlabels)
    plt.legend(loc="lower right")
    plt.title(title)
    fig1.tight_layout()
    fig1.savefig(os.path.join(save_dir, "shoreline_change_comparison.png"))
    plt.close()


def plot_avg_increase_marsh_elev(
        cascade,
        save_dir,
        start_domain,
        end_domain,
        comparison_year=None,
        figsize=(15,6),
        target_elev_change=None,
        calib_name="",
):
    """
    calculates the average change in elevation between "marsh" cells and
    plots the average for each ib3d domain, along with the overall average
    of all domains
    :param cascade: cascade class loaded from the output npz file
    :param save_dir: directory to save the figure
    :param comparison_year: specific model year for comparison to initial
        if None, use the last time step
    :param figsize: size of the output figure
    :param target_elev_change: float [m]
        anticipated avg change in marsh elevation over the time period
        gets plotted as horizontal line on the output figure
    :return: fig
    """
    plt.rcParams["font.size"] = 16

    # set barrier3d and marsh classes for easier calling
    ib3ds = end_domain - start_domain
    b3d = cascade.barrier3d
    marsh = cascade.marsh
    avg_elev_change_ib3d = np.ones(ib3ds)*np.nan

    # loop through each domain and find the average difference in the marsh elevation
    for i in range(start_domain, end_domain,):
        initial_elev = b3d[i].DomainTS[0]
        if comparison_year is None:
            final_elev = b3d[i].DomainTS[-1]
        else:
            final_elev = b3d[i].DomainTS[comparison_year]

        # initial cells that were identified as marsh cells
        min_marsh_elev = marsh[i]._m_min  # dam MHW
        max_marsh_elev = marsh[i]._m_max  # dam MHW
        # min_marsh_elev = -0.29
        # max_marsh_elev = 0 # dam MHW
        initial_marsh_cells = np.where((initial_elev > min_marsh_elev) & (initial_elev < max_marsh_elev))
        # since barrier changes width over time, cells that existed to start with
        # may no longer exist, or the indices could be different, so find new marsh cells
        final_marsh_cells = np.where((final_elev > min_marsh_elev) & (final_elev < max_marsh_elev))
        # if there were no marsh cells to begin with, just keep the array value np.nan
        # otherwise, compare average of initial elev with average of final
        if len(initial_marsh_cells[0])>0:
            initial_marsh_elev = initial_elev[initial_marsh_cells]
            avg_initial_elev = np.mean(initial_marsh_elev)
            final_marsh_elev = final_elev[final_marsh_cells]
            avg_final_elev = np.mean(final_marsh_elev)
            avg_elev_change = avg_final_elev - avg_initial_elev  # positive means they grew
            # convert to m and update array value
            avg_elev_change_m = avg_elev_change * 10
            avg_elev_change_ib3d[i-start_domain] = avg_elev_change_m

    # plot the avg per domain and the avg of all domains
    overall_avg = round(np.nanmean(avg_elev_change_ib3d),3)
    std = round(np.nanstd(avg_elev_change_ib3d),3)
    domains = np.arange(0,ib3ds,1)
    fig1, ax1 = plt.subplots(figsize=figsize)
    plt.plot(avg_elev_change_ib3d, marker="o")
    if target_elev_change is not None:
        plt.axhline(y=target_elev_change, color="grey", linewidth=0.5)
    plt.xticks(domains, domains)
    plt.ylim(0,0.2)
    ax1.text(x=0.02,y=0.92,s="overall avg = {0} m".format(overall_avg), transform=ax1.transAxes)
    ax1.text(x=0.02,y=0.86,s="std deviation = {0} m".format(std), transform=ax1.transAxes)
    plt.xlabel("iB3D Domain")
    plt.ylabel("avg change in elevation (m)")
    plt.title("{0} \n avg change in elevation of cells defined as 'marsh'".format(calib_name))
    plt.tight_layout()
    fig1.savefig(os.path.join(save_dir, "avg_change_marsh_elev.png"))
    plt.close()


def plot_percent_organic_mineral_accretion(
        cascade,
        save_dir,
        start_domain,
        end_domain,
        figsize=(15,6),
        calib_name=""
):
    """
    plots the mineral vs organic contributions to accretion
    :param cascade: cascade class loaded from the output npz file
    :param save_dir: directory to save the figure
    :param figsize: size of the output figure
    :return: fig
    """
    plt.rcParams["font.size"] = 16
    # create the save folder if it does not already exist
    if not os.path.exists(save_dir):
        os.makedirs(save_dir)

    # set barrier3d and marsh classes for easier calling
    ib3ds = end_domain - start_domain
    marsh = cascade.marsh
    years = cascade._nt
    years_array = np.arange(0,years)

    blues_cmap = colormaps['Blues']
    blues = blues_cmap(np.linspace(0.2, 1, years))  # n evenly spaced colors
    fig2, ax2 = plt.subplots(figsize=figsize)  # plot all years on one figure

    domains = np.arange(0, ib3ds, 1)
    legend_elements = []

    for y in years_array:
        # initialize empty lists each year bc we want to plot all ib3ds for a single year
        percent_o_list = []
        percent_m_list = []
        fig1, ax1 = plt.subplots(figsize=figsize)
        # loop through each domain
        for i in range(start_domain, end_domain):
            organic = marsh[i]._organic_accretion_TS[y]  # organic contribution for this ib3d and this year
            mineral = marsh[i]._mineral_accretion_TS[y]  # mineral contribution for this ib3d and this year
            total = organic + mineral  # total for this ib3d this year
            # if total is zero, set to 0 for calcs
            if total == 0:
                percent_o = 0  # percent for this ib3d this year
                percent_m = 0
            else:
                percent_o = organic/total * 100  # percent for this ib3d this year
                percent_m = mineral/total * 100
            percent_o_list.append(percent_o)
            percent_m_list.append(percent_m)

        # plot all ib3d for this year - stacked bar chart
        # organic percent on bottom of the bar
        ax1.bar(domains, percent_o_list, label="organic")
        # stack mineral on top
        ax1.bar(domains, percent_m_list, bottom=percent_o_list, label="mineral")
        # combined line plot
        ax2.plot(domains, percent_o_list, c=blues[y], marker="o")
        ax2.plot(domains, percent_m_list, c=blues[y], marker="x")
        # create custom legend items for the combined plot (ax2)
        if y==0:
            legend_elements.append(Line2D([0],[0], marker="o", color="w", markerfacecolor='k', label="organic"))
            legend_elements.append(Line2D([0], [0], marker="x", color="w", markeredgecolor='k', label="mineral"))
        legend_elements.append(Line2D([0],[0], color=blues[y], label="year {0}".format(y)))
        ax1.set_xticks(domains, domains)
        # plt.ylim(0,0.2)
        ax1.set_xlabel("iB3D Domain")
        ax1.set_ylabel("percent")
        ax1.set_title("Year {0} \n organic vs mineral contributions to accretion".format(y))
        ax1.legend()
        fig1.tight_layout()
        fig1.savefig(os.path.join(save_dir, "accretion_contributions_year{0}.png").format(y))
        plt.close()


    ax2.set_xlabel("iB3D Domain")
    ax2.set_ylabel("percent")
    ax2.set_title("{0} \n organic vs mineral contributions to accretion".format(calib_name))
    ax2.set_xticks(domains, domains)
    # custom legend
    ax2.legend(handles=legend_elements, fontsize=10, loc="center right")
    fig2.tight_layout()
    fig2.savefig(os.path.join(save_dir, "accretion_contributions.png"))
    plt.close()


def plot_percent_marsh(
        cascade,
        save_dir,
        start_domain,
        end_domain,
        figsize=(15,6),
        calib_name=""
):
    """
    calculates the average change in elevation between "marsh" cells and
    plots the average for each ib3d domain, along with the overall average
    of all domains
    :param cascade: cascade class loaded from the output npz file
    :param save_dir: directory to save the figure
    :param figsize: size of the output figure
    :return: fig
    """
    plt.rcParams["font.size"] = 16

    # create the save folder if it does not already exist
    if not os.path.exists(save_dir):
        os.makedirs(save_dir)

    # set barrier3d and marsh classes for easier calling
    ib3ds = end_domain - start_domain
    b3d = cascade.barrier3d
    marsh = cascade.marsh
    years = cascade._nt
    years_array = np.arange(0,years)

    blues_cmap = colormaps['Blues']
    blues = blues_cmap(np.linspace(0.2, 1, years))  # n evenly spaced colors
    fig1, ax1 = plt.subplots(figsize=figsize)  # plot all years on one figure

    domains = np.arange(0, ib3ds, 1)

    for y in years_array:
        # initialize empty lists each year bc we want to plot all ib3ds for a single year
        percent_marsh_list = []
        # loop through each domain
        for i in range(start_domain, end_domain):
            domain = b3d[i].DomainTS[y]  # domain for this ib3d this year, dam MHW
            # cells that are identified as marsh cells
            min_marsh_elev = marsh[i]._m_min  # dam MHW
            max_marsh_elev = marsh[i]._m_max  # dam MHW
            marsh_cells = np.where((domain > min_marsh_elev) & (domain < max_marsh_elev))
            total_marsh = len(marsh_cells[0])  # since np.where returns rows and cols in two separate arrays, they are
            # the same size and we can use either to get total number of cells
            total_cells = np.shape(domain)[0] * np.shape(domain)[1]
            percent_marsh = total_marsh/total_cells*100
            percent_marsh_list.append(percent_marsh)

        ax1.plot(domains, percent_marsh_list, c=blues[y], label=y)

    ax1.set(
        xlabel="iB3D Domain",
        ylabel="percent marsh",
        title="{0} \n percent of cells defined as 'marsh'".format(calib_name),
        xticks=domains,
        xticklabels=domains,
        ylim=[0,100],
        xlim=[-0.5,ib3ds-0.5]
    )
    ax1.legend(title="year", loc="upper right", bbox_to_anchor=(1.1, 1))
    fig1.tight_layout()
    fig1.savefig(os.path.join(save_dir, "marsh_percents.png"))
    plt.close()


def plot_marsh_elev_change_per_domain(
        cascade,
        save_dir,
        start_domain,
        end_domain,
        figsize=(15,10),
):
    """
    calculates the average change in elevation between "marsh" cells and
    plots the average for each ib3d domain, along with the overall average
    of all domains
    :param cascade: cascade class loaded from the output npz file
    :param save_dir: directory to save the figure
    :param figsize: size of the output figure
    :param start_domain: the first real domain (in case there are buffers)
    :param end_domain: the last real domain (in case there are buffers)
    :return: fig
    """
    plt.rcParams["font.size"] = 16
    plt.ioff()  # dont show figure pop-up when it's first created

    # set barrier3d and marsh classes for easier calling
    marsh = cascade.marsh
    years = cascade._nt
    years_array = np.arange(1,years)
    # years_array = [1]

    # create the save folder if it does not already exist
    if not os.path.exists(save_dir):
        os.makedirs(save_dir)

    # add all years to a single folder for ib3ds
    # loop through each domain
    for i in range(start_domain, end_domain):
        # make subfolders for each domain to save their individual years in a single folder
        local_save_dir = os.path.join(save_dir, "ib3d_{0}".format(i-start_domain))
        # create the save folder if it does not already exist
        if not os.path.exists(local_save_dir):
            os.makedirs(local_save_dir)
        # create a gif for each ib3d
        frames = []
        for y in years_array:
            marsh_accretion = marsh[i]._accretion_TS[y]  # [m] accretion for this ib3d this year, dam MHW
            marsh_compaction = marsh[i]._compaction_TS[y]  # [m] compaction for this ib3d this year, dam MHW
            net_elev_change = marsh_accretion - marsh_compaction  # [m]
            pre_elev = marsh[i]._pre_marsh_elev[y]

            fig1= plt.figure(figsize=figsize)

            # elevation changes from marsh dynamics
            ax1 = fig1.add_subplot(121)  # rows, cols, plot number
            mat1 = ax1.matshow(
                pre_elev*10,
                cmap="terrain",
                vmin=-3,
                vmax=5,
            )
            cbar = fig1.colorbar(mat1)
            cbar.set_label('m MHW', rotation=270, labelpad=10)
            ax1.set(
                xlabel="alongshore distance",
                ylabel="cross-shore distance",
                # title="domain at start of marsh dynamics".format(y),
            )
            ax1.set_title("domain at start of marsh dynamics".format(y), fontsize=16)
            plt.gca().xaxis.tick_bottom()
            # also plot the marsh cells on ax3 as dots
            # initial cells that were identified as marsh cells
            min_marsh_elev = marsh[i]._m_min  # dam MHW
            max_marsh_elev = marsh[i]._m_max  # dam MHW
            initial_marsh_cells = np.where((pre_elev > min_marsh_elev) & (pre_elev < max_marsh_elev))
            rows = initial_marsh_cells[0]
            cols = initial_marsh_cells[1]
            ax1.scatter(cols, rows, color="k", s=2, label="marsh cells")
            ax1.legend(loc="lower left", markerscale=3, fontsize=12)

            # elevation changes from marsh dynamics
            ax2 = fig1.add_subplot(122)  # rows, cols, plot number
            mat2 = ax2.matshow(
                net_elev_change,
                cmap="bwr_r",
                vmin=-0.03,
                vmax=0.03,
            )
            cbar = fig1.colorbar(mat2)
            cbar.set_label('meters', rotation=270, labelpad=10)
            ax2.set(
                xlabel="alongshore distance",
                ylabel="cross-shore distance",
                title="change in elevation from marsh dynamics",
            )
            plt.gca().xaxis.tick_bottom()
            ax2.set_title("change in elevation from marsh dynamics".format(y), fontsize=16)

            # ax2.scatter(cols, rows, color="k", s=3, label="marsh cells")
            # ax2.legend(loc="lower left", markerscale=3, fontsize=12)


            fig1.suptitle("iB3D {0} - Year {1}".format(i-start_domain, y))
            # once all years are plotted, save the figure
            fig1.tight_layout()
            fig1.savefig(os.path.join(local_save_dir, "iB3D{0}_year{1}.png".format(i-start_domain, y)))
            plt.close(fig1)
            # for the gif
            filename = os.path.join(local_save_dir, "iB3D{0}_year{1}.png".format(i-start_domain, y))
            frames.append(iio.imread(filename))

        # make a gif of all of them!
        iio.mimwrite(os.path.join(local_save_dir,"marsh.gif"), ims=frames, duration=500, loop=0)
        print()
        print("[ * iB3D {0} marsh GIF successfully generated * ]".format(i-start_domain))


def gif_creator(frames, save_dir, name, duration=500):
    """
    create a gif of the input frames
    :param name: name of the gif without extension
    :param save_dir: location to save the gif
    :param frames: list of pictures to make into a gif
    :return: gif file save to the specified directory
    """
    # create the save folder if it does not already exist
    if not os.path.exists(save_dir):
        os.makedirs(save_dir)
    # make a gif of all of them!
    iio.mimwrite(os.path.join(save_dir, "{0}.gif".format(name)), ims=frames, duration=duration, loop=0)
    print()
    print("[ * {0} GIF successfully generated * ]".format(name))


def plot_beach_widths(
        cascade,
        save_dir,
        start_domain,
        end_domain,
        figsize=[10,5],
        calib_name=""
):
    """
    plots beach width along all domains on one figure
    :param cascade: the cascade class from an output file
    :param save_dir: location to save the figure
    :param figsize:
    :return:
    """
    # plot parameters
    plt.rcParams["font.size"] = 12
    plt.ioff()

    # create the save folder if it does not already exist
    if not os.path.exists(save_dir):
        os.makedirs(save_dir)

    # tmax is same for all
    tmax = cascade._nt
    blues_cmap = colormaps['Blues']
    blues = blues_cmap(np.linspace(0.2, 1, tmax))  # n evenly spaced colors
    markers = list(Line2D.markers.keys())

    # cascade already has all beach widths per domain and time period
    ib3ds = end_domain - start_domain
    all_widths = np.array(cascade._beach_width)  # nrows = ib3ds, ncols = nyears
    real_domain_widths = all_widths[start_domain:end_domain, :]

    # plot each column, which corresponds to a year and has one value per domain
    fig1 = plt.figure(figsize=figsize)
    ax1 = fig1.add_subplot(111)  # rows, cols, plot number
    xlabel = "iB3D domain"
    ylabel = "beach width (m)"
    for y in range(tmax):
        ax1.plot(real_domain_widths[:,y], c=blues[y], marker=markers[y], label="year {0}".format(y))
    # other plot features
    ax1.legend(loc="center left", bbox_to_anchor=(1.02, 0.5))  # places the corner of the legend specified by loc at x, y
    ax1.set_ylabel(ylabel)
    ax1.set_xlabel(xlabel)
    ax1.set_xticks(np.arange(0,ib3ds,1))
    ax1.set_xlim(-0.5,ib3ds-0.5)
    ax1.set_ylim(-5,105)
    ax1.set_title("{0}".format(calib_name))
    # save the figure
    fig1.tight_layout()
    fig1.savefig(os.path.join(save_dir, "beach_widths.png"))
    plt.close(fig1)


def plot_and_save_every_shoreline_year(
        cascade,
        save_dir,
        start_domain,
        end_domain,
        figsize=[10,4],
        seaward_pos=True,
        ylims=False,
        calib_name="",
):
    """
    :param cascade: cascade class loaded from the output npz file
    :param years: list of the year(s) you want to plot
    :param figsize: size of the figure
    :param seaward_pos: if True, an increase in shoreline position
        corresponds to seaward movement of the barrier
    :param ylims: ylims of the figure, optional
    :return: fig

    Shoreline positions for a model year over each domain

    """
    # create the save folder if it does not already exist
    if not os.path.exists(save_dir):
        os.makedirs(save_dir)

    plt.rcParams["font.size"] = 16
    tmax = cascade._nt

    # always plot the real ib3d domains
    n_domains = end_domain - start_domain

    # save each file to make a gif
    frames = []

    for year in range(tmax):
        fig1 = plt.figure(figsize=figsize)
        shorelines = []
        # group all domains from the same year in one list
        for iB3D in range(start_domain, end_domain):
            b3d = cascade.barrier3d[iB3D]
            if seaward_pos:
                x_s = b3d.x_s_TS[year] * -10  # in b3d, shorelines are in dam
                ylab = "Shoreline Position (m) \n <--- landward || seaward --->"
            else:
                x_s = b3d.x_s_TS[year] * 10  # in b3d, shorelines are in dam
                ylab = "Shoreline Position (m) \n <--- seaward || landward --->"
            shorelines.append(x_s)  # all shorelines per domain
        plt.plot(shorelines, marker='o', markersize=4, label="year {0}".format(year))
        plt.ylabel(ylab)
        plt.xlabel("iB3D Domain")
        plt.title(calib_name)
        if ylims:
            plt.ylim(ylims)
        plt.xlim(-0.5, n_domains - 0.5)
        xlabels = np.arange(0, n_domains)
        plt.xticks(xlabels, labels=xlabels)
        plt.legend()
        fig1.tight_layout()
        fig1.savefig(os.path.join(save_dir, "shorelines_all_domains_year{0}.png".format(year)))
        plt.close()

        # prepare gif
        filename = os.path.join(save_dir, "shorelines_all_domains_year{0}.png".format(year))
        frames.append(iio.imread(filename))

    # create gif once all files are added
    gif = os.path.join(save_dir, "shorelines.gif")
    iio.mimwrite(gif, ims=frames, duration=500, loop=0)
    print("\n [ * shorelines GIF successfully generated * ]")
