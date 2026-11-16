# Lexi (Van Blunk) Fiegelist
# last updated: September 21, 2026

"""Simulate marsh dynamics in CASCADE

This module provides functions for modifying a barrier segment from Barrier3D --
consisting of an interior grid with "marsh" cells to replicate marsh dynamics
including:

1. marsh platform accretion based on the sum of mineral and organic contributions of mud-sized particles
2. marsh platform decomposition based on organic sediment within the marsh soil profile
3. OPTIONAL: thin layer placement

These formulations were modified from PyBMFT-C (Reeves et al., 2023) which combined Barrier3D (Reeves et al., 2021)
with CoLT (Valentine et al., 2023). CoLT added carbon cycling to BMFT (Kirwan et al., 2016)

References
----------
.. [1] Reeves, I. R. B., Moore, L. J., Valentine, K., Fagherazzi, S., & Kirwan, M. L. (2023).
Sediment Exchange Across Coastal Barrier Landscapes Alters Ecosystem Extents.
Geophysical Research Letters,
50(14), e2023GL103680. https://doi.org/10.1029/2023GL103680


.. [2] Valentine, K., Herbert, E. R., Walters, D. C., Chen, Y., Smith, A. J., & Kirwan, M. L. (2023).
csdms-contrib/colt: V1.0 [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.7625873


.. [3] Kirwan, M. L., Walters, D. C., Reay, W. G., & Carr, J. A. (2016).
Sea level driven marsh expansion in a coupled model of marsh erosion and migration.
Geophysical Research Letters,
43(9), 4366–4373. https://doi.org/10.1002/2016GL068507


Notes
-----
Changes from PyBMFT-C
- we assume all contributions from suspended sediment in the bay are mineral (no organic)
- we assume alloch. organic matter gets deposited regardless of vegetation presence
- alloch. organic matter is deposited exponentially based on the distance of each cell from the marsh edge (no ponding)
- there are no fluxes calculated here, so "marsh" cells are determined based on elevation only
    - previously, the transect was split into bay, marsh, and forest cells
    where the width of the bay determined the start of the marsh
    - we don't calculate bay width, so the user-input marsh elevations
    are used to define the start and end of the "marsh"
"""

import math
import numpy as np
from matplotlib import pyplot as plt
import copy


def adjust_decomp_array_size(self, interior_transect, sc_TS, year, c):
    """
    the yearly elevation and organic autochthonous arrays may need to change in size due to shoreline changes on
    either the marsh or barrier side. this is different from barrierbmft because the full length of the transect
    does not change in barrierbmft like it does here.

    :param self:
        marsh class
    :param interior_transect:
        cross-shore column of the interior domain (array)
    :param sc_TS:
        shoreline change list from barrier3d (list)
    :param year:
        model year (int)
    :param c:
        column index of the interior domain (int)
    :return shift_marsh:
        the index of where the marsh starts so the cells line up every year regardless
        of shoreline/baack-barrier position changes (int)
    """
    shoreline_change = int(
        sc_TS[year])  # neg = landward movement (lose cells), pos = seaward movement (add cells)
    # expected width due to shoreline changes
    expected_width = self._initial_width + sum(sc_TS[0:year + 1])

    # if the shoreline has moved seaward, add cells to the end of the arrays to account for wider interior
    # Note: if the shoreline has moved landward, the transect is smaller and fits within the current array
    if shoreline_change > 0:
        add_cells = int(sum(sc_TS[0:year + 1]) - self._cols_added_barrier[
            c])  # check if we need to extend the array on the barrier side
        if add_cells > 0:
            new_cols = np.ones([self._nt, add_cells]) * np.nan
            self._yearly_decomp_elev_TS[c] = np.append(self._yearly_decomp_elev_TS[c], new_cols, axis=1)
            new_cols_auto = np.zeros([self._nt, add_cells])
            self._yearly_organic_autoch_TS[c] = np.append(self._yearly_organic_autoch_TS[c], new_cols_auto, axis=1)
            self._cols_added_barrier[c] += add_cells
    # if the transect is not the expected size due to shoreline change, there was a change on the marsh side
    transect_width = len(interior_transect)
    width_dif = int(transect_width - expected_width)
    shift_marsh = 0
    # if the transect width is larger, we added cells to the marsh edge side
    if transect_width > expected_width:
        if self._cols_added_marsh[c] < width_dif:  # check if we need to extend array on the marsh side
            add_cells = int(width_dif - self._cols_added_marsh[c])
            new_cols = np.ones([self._nt, add_cells]) * np.nan
            self._yearly_decomp_elev_TS[c] = np.append(new_cols, self._yearly_decomp_elev_TS[c], axis=1)
            new_cols_auto = np.zeros([self._nt, add_cells])
            self._yearly_organic_autoch_TS[c] = np.append(new_cols_auto, self._yearly_organic_autoch_TS[c], axis=1)
            self._cols_added_marsh[c] += add_cells
        else:  # otherwise, we already have enough columns to contain the transect, but we need to adjust the start position of the marsh if it has lost a cell
            shift_marsh = int(self._cols_added_marsh[c] - width_dif)
    # we lost a column from the marsh edge, (i.e. if all cells get to -3 m MHW, they may be removed)
    elif transect_width < expected_width:
        shift_marsh = abs(width_dif) + self._cols_added_marsh[
            c]  # adjust the start and stop position of the marsh cells

    return shift_marsh


def find_non_marsh_cells(
        start_marsh,
        end_marsh,
        marsh_transect_length,
        full_transect_length,
        col_index,
):
    """
    this function is predominantly used for testing the marsh module. cells not included in the marsh transect should
    not change in elevation during the marsh module dynamics

    :param start_marsh_cell: int, first index of the marsh
    :param end_marsh_cell: int, last index of the marsh
    :param marsh_transect_length: int, length of the marsh transect
    :param full_transect_length: int, length of the full transect (marsh and non-marsh cells)
    :return: non_marsh_cells_rows_OG_index, non_marsh_cells_cols: both are lists of index values
    """
    # identify the cells that are NOT within the range of marsh cells
    if marsh_transect_length == 0:
        non_marsh_cells_rows = list(range(0, full_transect_length, 1))
    else:
        if start_marsh > 0 and end_marsh < full_transect_length - 1:
            non_marsh_cells_rows = list(range(0, start_marsh, 1)) + list(range(end_marsh + 1, full_transect_length, 1))
        elif start_marsh > 0:  # end of the marsh goes to the end of the transect
            non_marsh_cells_rows = list(range(0, start_marsh, 1))
        elif end_marsh < full_transect_length - 1:  # start of the marsh is at the start of the transect
            non_marsh_cells_rows = list(range(end_marsh + 1, full_transect_length, 1))

    # for debugging: total of marsh and non-marsh should be the length of the transect
    if len(non_marsh_cells_rows) + marsh_transect_length != full_transect_length:
        print("marsh cells + non-marsh cells do not equal the length of the transect")

    # for testing: append non-marsh cell rows/cols. one list per model year
    # EXCEPT these rows are after we flipped the domain, and we want the indices for the original
    # interior domain, so we have to subtract by the number of rows
    # note that we only flipped on one axis, so col indices have not changed
    non_marsh_cells_rows_OG_index = [(full_transect_length - 1) - v for v in non_marsh_cells_rows]
    non_marsh_cells_cols = list(
        np.ones(len(non_marsh_cells_rows), dtype=int) * col_index)  # there needs to be a col for each row index

    # for debugging: length of the rows and cols should be the same
    if len(non_marsh_cells_rows) != len(non_marsh_cells_cols):
        print("the non-marsh row list is not equal in length to the non-marsh columns list")

    return non_marsh_cells_rows_OG_index, non_marsh_cells_cols


def evolvemarsh(
        marshelevation,     # elevation domain, here it is the range of marsh cells
        msl,                # msl in m
        C_e,                # SSC at marsh edge (kg/m3)
        OCb,                # organic content of uppermost layer of bay sediment (%), currently set to 0.05
        tr,                 # tidal range, m
        numiterations,      # tidal iterations, currently set to 500
        P,                  # tidal period, 12.5 hours for semi-diurnal tide, converted to seconds
        ws,                 # settling velocity (m/s), currently set to 5 x 10-5
        timestep,           # 365 * (24 / 12.5)  # number of tidal cycles per year
        Bmax,               # maximum biomass (g/yr)
        Dmin,               # minimum depth below high water that marsh vegetation can grow (m)
        Dmax,               # maximum depth below high water that marsh vegetation can grow (m)
        rhoo,               # organic matter bulk density (kg/m3), set to 85
        rhos,               # sediment bulk density (kg/m3), set to 2000
        min_dep_method,     # method for mineral deposition, see options below
        plot,
        coeff               # coefficient for exponential distribution of mineral sediment
):
    """
    Calculates biomass and mineral and organic deposition for each cell in the marsh as a function of flooding
    frequency

    :param marshelevation: 1D array
        elevation transect [m MSL]
        here it is the full range of marsh cells (which may include some non-marsh cells by elev)
    :param msl: float
        this year's sea level [m MSL]
    :param C_e: float
        suspended sediment concentration at marsh edge [kg/m3]
    :param OCb: float
        organic content of uppermost layer of bay sediment (%)
    :param tr: float
        tidal range [m]
    :param numiterations: int
        tidal iterations, currently set to 500
    :param P: float
        tidal period [s], 12.5 hours for semi-diurnal tide, converted to seconds
    :param ws: float
        settling velocity [m/s]
    :param timestep: int
        number of tidal cycles per year
    :param Bmax: int
        maximum biomass [g/yr]
    :param Dmin: float
        minimum depth below high water that marsh vegetation can grow [m[
    :param Dmax: float
        maximum depth below high water that marsh vegetation can grow [m]
    :param rhoo: int or float
        organic matter bulk density [kg/m3]
    :param rhos: int or float
        sediment bulk density [kg/m3]
    :param min_dep_method
        method for mineral deposition, see options below
    :param plot: bool
        if True, make some plots to show dynamics
    :return:
    """
    plt.rcParams.update({"font.size": 16})

    # updates from original:
    # 1. convert elevation into meters
    # 2. we now have multiple transects that represent the marsh, so loop through all columns of the interior domain
    # 3. we need to identify the marsh cells

    # min_dep_method:
    # 1 for original
    # 2 for Brad's method

    dt = P/numiterations  # inundation time, seconds

    # np.save(r"C:\Users\Lexi\Documents\UNC\BarrierBMFT\marsh_elevation.npy", marshelevation)
    L = len(marshelevation)
    sedimentcycle = np.zeros([numiterations, L])
    depth = np.zeros([numiterations, L])
    C = np.zeros([L])

    plot_on = plot

    # Loop through a tidal cycle to determine flooding duration for each point in the marsh
    # time_submerged is used to calculate floodfraction but that is never used itself,
    # BUT the depth variable is used to calculate sediment deposition, so we definitely need that still
    for i in range(1, numiterations):
        # tidal cycle depth + depth of water above marsh elevation for this msl
        # some cells are below msl so they are negative depths
        depth_iteration = 0.5 * tr * math.sin(2 * math.pi * ((i + 1) * dt / P)) + (msl - marshelevation[0: L + 1])  # [m] Depth at each position in the marsh
        depth[i, :] = depth_iteration  # Store depths in array

    # -------------------------
    # Belowground Productivity (akin to vegetation trapping sediment)
    # Creates a biomass curve (Mariotti & Carr, 2014) where peak biomass occurs at a depth halfway between the maximum
    # depth for vegetation and the minimum (here, mean high water level)
    dm = msl + tr / 2 - marshelevation  # [m] Depth of the marsh surface below HWL at any given point

    if plot_on:
        # plot marsh elevation and marsh depth on same figure
        fig, ax1 = plt.subplots(1, 1, figsize=(10, 5), sharex="all")
        x_values = np.arange(0, L, 1)
        # Plot marsh elevation on the left y-axis
        ax1.plot(x_values, marshelevation, 'r', label='marsh elevation')
        ax1.set_xlabel('distance from marsh edge (m)')
        ax1.set_ylabel('marsh elevation (m MSL)', color='r')
        ax1.tick_params(axis='y', labelcolor='r')
        # Create a second y-axis
        ax2 = ax1.twinx()
        ax2.plot(x_values, dm, 'b', label='dm')
        xmin = 0
        xmax = L
        plt.hlines(Dmax, xmin, xmax, ls="dashed", colors="grey")
        plt.hlines(Dmin, xmin, xmax, ls="dashed", colors="grey")
        ax2.text(xmax-1.5, Dmax, "Dmax", size="x-small", va="bottom", c="grey")
        ax2.text(xmax-1.5, Dmin, "Dmin", size="x-small", va="bottom", c="grey")
        ax2.set_ylabel('marsh depth (m)', color='b')
        ax2.tick_params(axis='y', labelcolor='b')

    bgb = np.zeros([L])  # Belowground biomass
    organic_autoch = np.zeros([L])  # Autochthonous organic material

    for ii in range(L):
        if dm[ii] > Dmax:  # If depth is too deep to sustain vegetation, there is no production
            bgb[ii] = 0  # [g] Mudflat
            organic_autoch[ii] = 0  # [g] No autochthonous material stored in the soil; we do not multiply by lingin
            # content (as in earlier version of the model) because we subtract mass due to decomposition in the
            # 'decompose' function (this is still true, as we have a decompose function)
        elif dm[ii] <= Dmin:  # If depth is too shallow to sustain vegetation, there is very little belowground productivity
            bgb[ii] = 0.1  # [g] "Forest" - really high marsh
            # bgb[ii] = 0  # [g] "Forest" - really high marsh
            organic_autoch[ii] = bgb[ii]  # [g/yr] Forest organic matter stored in soil
        else:  # water depth is ideal for vegetation growth
            bgb[ii] = Bmax * (dm[ii] - Dmax) * (dm[ii] - Dmin) / (0.25 * (-Dmin - Dmax) * (Dmax - 3 * Dmin))  # [g/yr] Marsh
            organic_autoch[ii] = bgb[ii]  # [g/yr] As mentioned above, no longer multiply by lingin content

    if plot_on:
        # FIRST SUBPLOT
        # plot marsh elevation and bgb on same figure
        fig, (ax1, ax3, ax5) = plt.subplots(3, 1, figsize=(10, 15), sharex="all")
        x_values = np.arange(0, L, 1)
        # Plot marsh elevation on the left y-axis
        ax1.plot(x_values, marshelevation, 'r', label='marsh elevation')
        ax1.set_ylabel('marsh elevation (m MSL)', color='r')
        ax1.tick_params(axis='y', labelcolor='r')
        # Create a second y-axis
        ax2 = ax1.twinx()
        ax2.plot(x_values, bgb/100, 'b', label='bgb')
        ax2.set_ylabel('biomass', color='b')
        ax2.tick_params(axis='y', labelcolor='b')
        ax2.set_ylim([0, 2600])

    # -------------------------
    # Mineral Deposition
    # contribution of sediment that is just suspended in the channel
    # coeff = -0.002  # Coefficient of -0.0031 is a fitted parameter for realistic marsh topography
    distance = 0  # [m] Initialize, distance from marsh edge
    if min_dep_method == 1:
        # Original (PyBMFTC version)
        # deposition of alloch. depends on autoch. (which represents presence of vegetation)
        # assumes that cells with vegetation will retain more sediment than cells without vegetation
        pond_index = []
        pond_y = []
        pond = False
        for xx in range(L):
            if bgb[xx] > 0:
                pond = False
                distance += 10  # [m] each cell is 10m in the cross-shore direction
                C[xx] = C_e * math.exp(coeff * distance)  # [kg/m3] Concentration at each marsh cell. Coefficient of -0.0031 is a fitted parameter for realistic marsh topography
            else:
                if not pond:  # Allow sediment supply to beyond first ponded cell: this is an ALTERATION/NEW ADDITION not included in original Matlab CoLT version
                    C_e = C_e * 0.9  # Decrease concentration at the new "marsh edge" by 10% with each subsequent pond formation
                    pond = True
                distance = 10  # [m]
                C[xx] = C_e  # [kg/m3]
                pond_index.append(xx)
                pond_y.append(C_e)

    elif min_dep_method == 2:
        # Brad's suggestion: always distribute sediment exponentially regardless of vegetation presence
        # does not include Ian's "pond" rule
        for xx in range(L):
            distance += 10  # [m] each cell is 10m in the cross-shore direction
            C[xx] = C_e * math.exp(
                coeff * distance)  # [kg/m3] Concentration at each marsh cell

    else:
        print("not a valid mineral deposition method")

    if plot_on:
        #-------------------------------------------------------
        # SECOND SUBPLOT
        # plot marsh elevation and Ce (SSCl) on same figure
        # Plot marsh elevation on the left y-axis
        ax3.plot(x_values, marshelevation, 'r', label='marsh')
        ax3.set_ylabel('marsh elevation (m MSL)', color='r')
        ax3.tick_params(axis='y', labelcolor='r')
        # Create a second y-axis
        ax4 = ax3.twinx()
        ax4.plot(x_values, C, 'b', label='SSC (kg/m3)')
        ax4.set_ylabel('SSCl (kg/m3)', color='b')
        ax4.tick_params(axis='y', labelcolor='b')
        ax4.set_ylim([0, 0.051])
        # plot the ponds as stars
        # if min_dep_method != 3:
        #     ax4.scatter(pond_index, pond_y, marker="*", c="b")

    # I think this calculates the suspended sediment at each part of a single tidal cycle where the tidal cycle was
    # broken into numiterations
    # IMPORTANT: only calculated for submerged cells, cells above the water line are kept at 0 (no deposition)
    for i in range(1, numiterations):
        tempdepth = depth[i, :]  # water depth at this moment in the tidal cycle
        tempy = np.zeros([L])
        tempy[tempdepth > 0] = C[tempdepth > 0] * ws * dt * (10*10)  # [kg] mass of mineral sediment deposited, where depth > 0
        # not entirely sure how tempy is in kg bc C is kg/m3, ws is m/s, and dt is s, so it seems like it is kg/m2
        # they are assuming 1m x 1m cells, but our cells are 10m x 10m, so I added the conversion
        sedimentcycle[i, :] = tempy
    # total suspended sediment deposition for a full year
    susp_dep = np.sum(sedimentcycle, axis=0) * timestep * 1000  # [g/yr] suspended sediment deposition in an entire year, in each cell
    # split where the suspended sediment comes from (no longer necessary since we are not calculating fluxes)
    mineral = susp_dep * (1 - OCb)  # [g] Mineral deposition of suspended sediment in a given year is equal determined by the organic content of the bay sediment
    organic_alloch = susp_dep * OCb  # [g] Organic deposition of suspended sediment is equal determined by the organic content of bay sed

    # new plot for final SSC vs SSCl
    if plot_on:
        #-------------------------------------------------------
        # plot marsh elevtion and Ce (SSCl) on same figure
        # plot elevation and SSC on the same figure beneath
        # Plot marsh elevation on the left y-axis
        fig2, (ax1, ax3) = plt.subplots(2, 1, figsize=(10, 15), sharex="all")
        x_values = np.arange(0, L, 1)
        # Plot marsh elevation on the left y-axis
        ax1.plot(x_values, marshelevation, 'r', label='marsh elevation')
        ax1.set_ylabel('marsh elevation (m MSL)', color='r')
        ax1.tick_params(axis='y', labelcolor='r')
        # Create a second y-axis
        ax2 = ax1.twinx()
        ax2.plot(x_values, C, 'b', label='SSC (kg/m3)')
        ax2.set_ylabel('SSCl (kg/m3)', color='b')
        ax2.tick_params(axis='y', labelcolor='b')
        ax2.set_ylim([0, 0.051])
        # plot the ponds as stars
        # if min_dep_method != 3:
        #     ax2.scatter(pond_index, pond_y, marker="*", c="b")
        # Plot marsh elevation on the left y-axis
        ax3.plot(x_values, marshelevation, 'r', label='marsh elevation')
        ax3.set_ylabel('marsh elevation (m MSL)', color='r')
        ax3.tick_params(axis='y', labelcolor='r')
        # Create a second y-axis
        ax4 = ax3.twinx()
        ax4.plot(x_values, susp_dep/1000, 'b', label='SSC (kg/yr)')
        # ax4.plot(x_values, tempy, 'b', label='SSC (kg/m3)')
        ax4.set_ylabel('SSC (kg/yr)', color='b')
        ax4.tick_params(axis='y', labelcolor='b')
        ax4.set_ylim([0, 7500])

    # -------------------------
    # Calculations & Conversions

    # Calculate thickness of new sediment (mineral+organic) based off LOI and its effect on density
    total = (mineral + organic_autoch + organic_alloch)  # [g/yr]
    # if all three are 0, get error message RuntimeWarning: invalid value encountered in divide, so set to nan instead
    zero_vals = np.where(total==0)[0]
    total[zero_vals] = np.nan
    loi = (organic_autoch + organic_alloch) / total
    density = 1 / ((loi / rhoo) + ((1 - loi) / rhos)) * 1000  # [g/m3] Bulk density is calculated according to Morris et al. (2016)
    density[np.isnan(density)] = 1  # If there is zero deposition, loi calculation will divide by zero and make density nan. Set density equal to 1 in this case, so that accretion is zero, instead of nan.

    accretion_volume = (mineral + organic_autoch + organic_alloch) / density  # [m3] accretion in a given year
    accretion = accretion_volume / (10 * 10)  # [m] accretion in a given year, cell size is 10 m by 10 m

    if plot_on:
        # THIRD SUBPLOT
        # plot marsh elevation and bgb on same figure
        # Plot marsh elevation on the left y-axis
        ax5.plot(x_values, marshelevation, 'r', label='marsh elevation')
        ax5.set_xlabel('distance from marsh edge (m)')
        ax5.set_ylabel('marsh elevation (m MSL)', color='r')
        ax5.tick_params(axis='y', labelcolor='r')
        # Create a second y-axis
        ax6 = ax5.twinx()
        ax6.plot(x_values, accretion, 'b', label='accretion')
        ax6.set_ylabel('accretion (m)', color='b')
        ax6.tick_params(axis='y', labelcolor='b')
        ax6.set_ylim([0, 0.061])
        # Add title and show plot
        fig.tight_layout()
        plt.show()

        # # save the figure
        # if min_dep_method == 2.5:
        #     fig.savefig(r"C:\Users\Lexi\Documents\UNC\BarrierBMFT\output_figures\option_2pt5_dmax_{0}".format(Dmax))
        # else:
        #     fig.savefig(
        #         r"C:\Users\Lexi\Documents\UNC\BarrierBMFT\output_figures\option_{0}_dmax_{1}".format(min_dep_method, Dmax))

    # Update elevation
    marshelevation += accretion

    return marshelevation, accretion, organic_autoch, organic_alloch, mineral


def decompose(
        x_m,
        x_f,
        yr,
        organic_dep_autoch,
        elevation,
        B,
        mui,
        mki,
        rhoo,
        shift_cells=0,
):
    """
    Decomposes all the autochthonous organic sediment within the marsh soil profile at a rate determined by depth

    :param x_m: int
        the index of the first marsh cell in the full transect (but not shofted array)
    :param x_f: int
        the index of the last marsh cell in the full transect (but not shifted array)
    :param yr: int
        current model year
    :param organic_dep_autoch: array
        the yearly array of autoch. organic matter values [g/yr]
        the array is for one FULL transect extending from the first interior cell to the bay
        each row corresponds to a model year, so most recent years are on the bottom
    :param elevation: array
        the yearly array of elevations [m MSL]
        the array is for one FULL transect extending from the first interior cell to the bay
        each row corresponds to a model year, so most recent years are on the bottom
    :param B: int
        FULL transect width (bay, marsh, and barrier interior)
    :param mui: float
        marsh layer depth (as in the mud/dirt) where decomp goes to 0 [m]
        a.k.a. the maximum depth for decomposition to occur
    :param mki: float
        decomposition coefficient
    :param rhoo: int or float
        organic matter bulk density [kg/m3]
    :param shift_cells: int
        the adjustment that is made to align the yearly elevation and autoch. matter arrays over time
    :return
        updated yearly elevation array with compaction,
        compaction array that is only the length of the transect (not historical adjustments),
        updated organic autoch values
    """
    # compaction values are calculated for the whole transect, not just the marsh transect
    compaction = np.zeros([B])
    compaction_volume = np.zeros([B])

    # Decompose the marsh sediment
    # yearly elev and autoch. matter are in the shifted frame of reference
    for x in range(x_m, x_f+1):  # Loop through each marsh cell in the domain
        decomp = np.zeros([yr + 1])  # [m]
        for tempyr in range(yr, 0, -1):  # Loop through each layer of sediment in each cell, starting at the most recently deposited layer of sediment at the surface
            # but the most recent layer is actually on the "bottom" of the array because row number increases as you go down the rows
            depth = elevation[yr, x+shift_cells] - elevation[tempyr, x+shift_cells]  # Depth of sediment layer below the surface
            if np.isnan(depth):
                depth = 0
            if depth > mui:  # Maximum depth at which decomposition occurs
                decomp[tempyr] = 0
                break
            else:
                decomp[tempyr] = organic_dep_autoch[tempyr, x+shift_cells] * (mki * math.exp(-depth / mui))  # [g] Mass of organic material decomposed from a given "pocket" of sediment
                organic_dep_autoch[tempyr, x+shift_cells] -= decomp[tempyr]  # [g] Autochthonous organic material in a given "pocket" of sediment updated for decomposition
        # compaction is in reference to just the transect length, not the shifted cells
        compaction_volume[x] = np.sum(decomp) / 1000 / rhoo  # [m3] Total compaction in a given cell is a result of the sum of all decomposition in that cell
        compaction[x] = compaction_volume[x] / (10 * 10)  # [m] Total compaction based on cell size is 10 m by 10 m

    # Update the elevation of only the most recent layer
    elevation[yr, x_m+shift_cells:x_f+shift_cells+1] -= compaction[x_m:x_f+1]

    return elevation[yr, x_m+shift_cells:x_f+shift_cells+1], compaction, organic_dep_autoch


def thin_layer_placement(
        full_int_domain,
        min_TLP_elev,
        max_TLP_elev,
):
    """
    simulates a thin layer placement by setting all cells (below a threshold)
    to a specific elevation. to give the domain some variance in elevation,
    a random value is assigned between the min and max provided
    :param full_int_domain: array
        all interior domain cells (not just marsh) in dam MHW
    :param max_marsh_elev: float
        self._m_max (which is in dam MHW)
    :param min_TLP_elev: float
        target elevation for the thin layer placement (dam MHW)
    :param max_TLP_elev: float
        target elevation for the thin layer placement (dam MHW)
    :return: updated interior array elevations with same shape
    """

    # produces a tuple where position 0 is rows and position 1 is corresponding cols
    marsh_cells = np.where(full_int_domain<min_TLP_elev)
    # set all those cells to a value within the specified range
    full_int_domain[marsh_cells] = np.random.uniform(low=min_TLP_elev, high=max_TLP_elev, size=np.shape(marsh_cells[0]))

    return full_int_domain


def dredge_channel(b3d):
    """
    simulates dredging the bay or channel specifically to keep the back-barrier position fixed
    therefore, if overwash made its way to the end of the domain, those cells are reset to an
    elevation of -3 m MHW (or whatever the bay elevation is in b3d)
    :return: updated interior array elevations with same shape
    """
    # since we are running this AFTER b3d update, use time index-1
    year = b3d.time_index - 1
    current_width = np.shape(b3d.InteriorDomain)[0]
    # expected width due to shoreline changes
    initial_width = np.shape(b3d.DomainTS[0])[0]
    expected_width = initial_width + sum(b3d.ShorelineChangeTS[0:year + 1])
    # if the expected width is greater, there was a new row added
    if current_width > expected_width:
        added_rows = int(current_width - expected_width)
        # set all those rows to bay elevation
        b3d.InteriorDomain[-added_rows:,:] = -b3d.BayDepth

        # Remove all rows of bay without any deposition from the domain
        check = 1
        while check == 1:
            if all(x <= -b3d.BayDepth for x in b3d.InteriorDomain[-1, :]):
                b3d.InteriorDomain = np.delete(b3d.InteriorDomain, (-1), axis=0)
            else:
                check = 0

        # update DomainTS
        b3d.DomainTS[b3d.time_index-1] = b3d.InteriorDomain

        # recalculate barrier height
        new_ave_interior_height = np.average(
            b3d.InteriorDomain[
                b3d.InteriorDomain >= b3d.SL
                ]  # all in dam MHW
        )
        b3d.h_b_TS[-1] = new_ave_interior_height

        # recalculate and save avg interior width
        _, _, new_ave_interior_width = b3d.FindWidths(b3d.InteriorDomain, b3d.SL)
        b3d.InteriorWidth_AvgTS[-1] = new_ave_interior_width

        # replace value of x_b_TS with new InteriorWidth_Avg
        b3d.x_b_TS[-1] = b3d.x_s_TS[-1] + new_ave_interior_width


class Marsh:
    """apply marsh dynamics

    Examples
    --------
    # >>> from cascade.marsh_dynamics import Marsh
    # >>> marsh = Marsh()
    # >>> marsh.update(INPUTS)
    """

    def __init__(
        self,
        RSLR,               # rate of SLR in m/yr
        C_e,                # SSC at marsh edge (kg/m3)
        OCb,                # organic content of uppermost layer of bay sediment (%), currently set to 0.05
        numiterations,      # tidal iterations, currently set to 500
        P,                  # tidal period, 12.5 hours for semi-diurnal tide, converted to seconds
        ws,                 # settling velocity (m/s), currently set to 5 x 10-5
        n_tidal_cycles,     # 365 * (24 / 12.5)  # number of tidal cycles per year
        Bmax,               # g/m2/yr
        Dmin,               # minimum depth below high water that marsh vegetation can grow (m)
        Dmax,               # maximum depth below high water that marsh vegetation can grow (m)
        rhoo,               # organic matter bulk density (kg/m3), set to 85
        rhos,               # sediment bulk density (kg/m3), set to 2000
        mui,                # depth in marsh where decomp goes to 0 (m)
        mki,                # decomp coefficient
        mineral_sed_decay_coeff,  # exponential decay coefficient for distribution of mineral sediment
        m_min,              # minimum elevation that is considered marsh (dam MHW)
        m_max,              # maximum elevation that is considered marsh (dam MHW)
        time_step_count,    # total model time steps
        alongshore_length,  # alongshore length of the barrier (500 m or 50 cells)
        tidal_amplitude,    # tidal amplitude (m)
        initial_width,      # initial width of the barrier
        bay_depth=3,        # bay depth (m MHW)
        accretion_method=1, # method for mineral deposition
        enable_TLP=False,   # specify if thin layer placement occurs (bool)
        TLP_years = [],     # specify years when thin layer placement occurs for this iB3D domain (list)
        min_TLP=0,          # minimum elevation for thin layer placement sediment (dam MHW)
        max_TLP=1,          # maximum elevation for thin layer placement sediment (dam MHW)
    ):
        """

        """

        # initial variables
        self._RSLR = RSLR  # m/yr
        self._SSCb = C_e  # kg/m3
        self._OCb = OCb  # %
        self._numiterations = numiterations
        self._P = P  # seconds
        self._ws = ws  # m/s
        self._n_tides = n_tidal_cycles
        self._Bmax = Bmax * (10*10)  # g/yr - adjusted for a 10mx10m cell
        self._Dmin = Dmin  # m
        self._Dmax = Dmax  # m
        self._rhoo = rhoo  # kg/m3
        self._rhos = rhos  # kg/m3
        self._mui = mui  # m
        self._mki = mki
        self._m_min = m_min
        self._m_max = m_max
        self._nt = time_step_count
        self._amp = tidal_amplitude  # m
        self._tr = tidal_amplitude * 2  # m
        self._initial_width = initial_width
        self._bay_depth = bay_depth  # m MHW
        self._accretion_method = accretion_method
        self._enable_TLP = enable_TLP
        self._TLP_years = TLP_years
        self._min_TLP = min_TLP
        self._max_TLP = max_TLP
        self._mineral_sed_decay_coeff = mineral_sed_decay_coeff

        # initialize other variables that do not have inputs
        self._inundation_time = P / numiterations  # seconds

        # initialize empty arrays to keep track of variables at each model time step
        self._marsh_elevation = [np.nan] * self._nt
        self._yearly_decomp_elev_TS = [np.nan] * alongshore_length
        self._yearly_organic_autoch_TS = [np.nan] * alongshore_length
        self._accretion_TS = [np.nan] * self._nt
        self._compaction_TS = [np.nan] * self._nt
        self._msl = np.linspace(
            1, self._nt, num=self._nt) * self._RSLR  # [m] Mean sea level over time relative to start
        self._cols_added_marsh = np.zeros(alongshore_length, dtype=int)
        self._cols_added_barrier = np.zeros(alongshore_length, dtype=int)
        self._pre_marsh_elev = [np.nan] * self._nt
        self._non_marsh_cells = [np.nan] * self._nt # this will be filled with tuples
        self._mineral_accretion_TS = np.zeros(self._nt)  # track mineral vs organic contributions to accretion
        self._organic_accretion_TS = np.zeros(self._nt)  # track mineral vs organic contributions to accretion

        # initialize arrays for decomp so the rows are the total model duration and columns are barrier width
        # NOTE: I added code in the update function to account for varying barrier width through time
        for c in range(alongshore_length):
            self._yearly_decomp_elev_TS[c] = np.ones([self._nt, initial_width]) * np.nan  # time is years and width is dam
            self._yearly_organic_autoch_TS[c] = np.zeros([self._nt, initial_width])  # zeros are better for this array bc nothing
            # happens when this value is zero

        # initialize the time index variable (changed to b3d_time_step in the update function)
        self._time_index = 0

    def update(self, interior_domain, model_year, shoreline_changeTS):

        self._time_index = model_year
        self._pre_marsh_elev[model_year] = copy.deepcopy(interior_domain)  # used for testing, dam MHW
        bay_depth_mMHW = -self._bay_depth

        # bmft assumes the domain starts at the marsh edge and ends at the higher elevation "forest", so we need
        # to flip our domain so that 0 is the marsh edge (top is marsh edge, bottom is barrier edge)
        interior_domain = np.flip(interior_domain, axis=0)

        # add optional function for thin-layer spreading?
        if self._enable_TLP:
            if model_year in self._TLP_years:
                interior_domain = thin_layer_placement(
                    full_int_domain=interior_domain,
                    min_TLP_elev=self._min_TLP,
                    max_TLP_elev=self._max_TLP,
                )

        # we will need to convert the interior domain from dam MHW to m MSL
        interior_domain = interior_domain * 10  # convert to m
        water_cells = np.where(interior_domain == bay_depth_mMHW)
        non_water_cells = np.where(interior_domain != bay_depth_mMHW)
        # cells that are at -3 m are not changing over time, so we need to keep them constant here as well
        interior_domain[water_cells] = interior_domain[water_cells] + self._amp + self._RSLR
        # cells that are not at -3 have been lowered every year and need to be adjusted back up to SL
        interior_domain[non_water_cells] = interior_domain[non_water_cells] + self._msl[model_year] + self._amp + self._RSLR  # convert to MSL
        # interior_domain + self._msl[model_year] resets the barrier back to initial reference SL
        # self._amp + self._RSLR then converts MHW to MSL (I think)

        # here, we classify marsh cells based on their elevation. since they are set elevations (they are not decreasing
        # every year like the b3d domain), we do not need to add MSL[t], so we just convert from dam MHW to m MSL
        m_max_msl = (self._m_max * 10) + self._amp + self._RSLR
        m_min_msl = (self._m_min * 10) + self._amp + self._RSLR

        n_cols = np.shape(interior_domain)[1]
        barrier_width = int(np.shape(interior_domain)[0])

        # initialize accretion and compaction arrays
        self._accretion_TS[model_year] = np.zeros(np.shape(interior_domain))
        self._compaction_TS[model_year] = np.zeros(np.shape(interior_domain))

        # initialize non-marsh row and col arrays
        total_non_marsh_rows = []
        total_non_marsh_cols = []

        for c in range(n_cols):
            # initial transect
            transect = copy.deepcopy(interior_domain[:, c])

            # adjust the decomposition arrays that track marsh transects through time to account for shoreline and
            # marsh edge movements so they remain aligned properly
            shift_marsh = adjust_decomp_array_size(
                self=self,
                interior_transect=transect,
                sc_TS=shoreline_changeTS,
                year=model_year,
                c=c,
            )

            # add year 0 elevation to yearly decomposition elevation array
            if model_year == 1:
                self._yearly_decomp_elev_TS[c][0, 0:barrier_width+shift_marsh] = copy.deepcopy(transect)  # set the first row to the initial transect elevation

            # add this model year's transect, which should align correctly
            self._yearly_decomp_elev_TS[c][model_year, shift_marsh:barrier_width+shift_marsh] = copy.deepcopy(transect)  # m MSL

            # identify the marsh cells
            marsh_cells = np.where((transect <= m_max_msl) & (transect > m_min_msl))[0]  # if none, all cells are too high or too low to be marsh
            if len(marsh_cells) == 0:
                marsh_transect = []
                start_marsh_cell = []
                end_marsh_cell = []
            else:
                start_marsh_cell = np.min(marsh_cells)
                end_marsh_cell = np.max(marsh_cells)
                marsh_transect = transect[start_marsh_cell:end_marsh_cell+1]

            # for debugging/testing: find non marsh TRANSECT indices, returns indices based on original (B3D) orientation
            rows_to_add, cols_to_add = find_non_marsh_cells(
                start_marsh=start_marsh_cell,
                end_marsh=end_marsh_cell,
                marsh_transect_length=len(marsh_transect),
                full_transect_length = len(transect),
                col_index=c,
            )
            total_non_marsh_rows = total_non_marsh_rows + rows_to_add
            total_non_marsh_cols = total_non_marsh_cols + cols_to_add

            # if marsh_transect is empty, there are no marsh cells and we skip the calcs
            if len(marsh_transect) != 0:
                # marsh accretion
                marsh_transect, accretion, organic_autoch, organic_alloch, mineral = evolvemarsh(
                    marshelevation=marsh_transect,
                    msl=self._msl[model_year],
                    C_e=self._SSCb,
                    OCb=self._OCb,
                    tr=self._tr,
                    numiterations=self._numiterations,
                    P=self._P,
                    ws=self._ws,
                    timestep=self._n_tides,
                    Bmax=self._Bmax,
                    Dmin=self._Dmin,
                    Dmax=self._Dmax,
                    rhoo=self._rhoo,
                    rhos=self._rhos,
                    plot=False,
                    min_dep_method=self._accretion_method,
                    coeff=self._mineral_sed_decay_coeff,
                    )

                # store accretion values
                # currently oriented with marsh on top, dunes/ocean on bottom
                self._accretion_TS[model_year][start_marsh_cell:end_marsh_cell+1, c] = accretion  # [m]
                total_organic = np.sum(organic_autoch) + np.sum(organic_autoch)
                self._organic_accretion_TS[model_year] += total_organic  # we just want the overall value
                self._mineral_accretion_TS[model_year] += np.sum(mineral)
                # update the interior domain
                interior_domain[start_marsh_cell:end_marsh_cell+1, c] += accretion  # [m]

                # oriented marsh at column 0, dunes at last column, newest elevation layer on bottom, older on top
                # add the most recent marsh transect to the marsh cells
                self._yearly_decomp_elev_TS[c][model_year, start_marsh_cell+shift_marsh:end_marsh_cell+shift_marsh+1] = copy.deepcopy(marsh_transect)  # m MSL
                # previous time periods as well as marsh_transect updates
                self._yearly_organic_autoch_TS[c][model_year, start_marsh_cell+shift_marsh:end_marsh_cell+shift_marsh+1] = organic_autoch

                marsh_transect, compaction, organic_dep_autoch = decompose(
                        x_m=start_marsh_cell,
                        x_f=end_marsh_cell,
                        yr=model_year,
                        organic_dep_autoch=self._yearly_organic_autoch_TS[c],
                        elevation=self._yearly_decomp_elev_TS[c],
                        B=len(transect),
                        mui=self._mui,
                        mki=self._mki,
                        rhoo=self._rhoo,
                        shift_cells=shift_marsh
                    )

                # store compaction values
                # currently oriented with marsh on top, dunes/ocean on bottom
                self._compaction_TS[model_year][:, c] = compaction  # [m] compaction is the full transect, not just marsh
                # update the interior domain
                interior_domain[:, c] -= compaction  # [m]

        # convert back to m MHW - note that we have to apply the same conversion method as we did at the start
        # the water and non-water cells were identified after flipping so top was marsh edge, bottom was barrier edge
        # which is the current orientation bc we have not flipped it back yet
        interior_domain[non_water_cells] = interior_domain[non_water_cells] - (self._msl[model_year] + self._amp + self._RSLR)  # convert to MSL
        interior_domain[water_cells] = interior_domain[water_cells] - (self._amp + self._RSLR)  # convert to MSL
        # convert back to dam
        interior_domain = interior_domain / 10

        # re-flip the domain so it is oriented correctly for b3d (marsh/bay on bottom, barrier/ocean on top)
        interior_domain = np.flip(interior_domain, axis=0)
        self._marsh_elevation[model_year] = copy.deepcopy(interior_domain)  # dam MHW

        # keep in same orientation as b3d domain for comparison
        self._accretion_TS[model_year] = np.flip(self._accretion_TS[model_year], axis=0)
        self._compaction_TS[model_year] = np.flip(self._compaction_TS[model_year], axis=0)

        # save non-marsh cell rows and cols as tuple for easy implementation
        self._non_marsh_cells[model_year] = (total_non_marsh_rows, total_non_marsh_cols)

        return interior_domain
