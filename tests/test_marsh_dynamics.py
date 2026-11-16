# Lexi (Van Blunk) Fiegelist
# last updated: June 10, 2026

"""test the marsh dynamics module

Step 1. import the functions and test them with a full B3D domain
Step 2. write tests to ensure modules are functioning as we expect
Step 3. integrate into Cascade and test running cascade

"""
import copy
import os

import numpy as np
from numpy.testing import assert_array_almost_equal
import pytest
import shutil

# marsh versions
from cascade.marsh_dynamics import Marsh
from cascade.marsh_dynamics import evolvemarsh as evolve_cascade
from cascade.marsh_dynamics import decompose as decomp_cascade
from cascade.marsh_dynamics import adjust_decomp_array_size
from cascade.marsh_dynamics import thin_layer_placement

# BMFTC versions
from evolvemarsh import evolvemarsh as evolve_bmft
from decompose import decompose as decomp_bmft

# cascade
from cascade.cascade import Cascade

# BarrierBMFT
from barrierbmft.barrierbmft import BarrierBMFT

# set directory to folder
os.getcwd()

# -------------------------------------------------------------------------------------------------------------
# --------------------------------------- test the individual functions ---------------------------------------
# -------------------------------------------------------------------------------------------------------------
def test_evolvemarsh(datadir):
    """
    test to make sure the marsh growth function behaves the same as the barrierbmft growth function
    """
    for data_file in datadir.iterdir():
        shutil.copy(data_file, ".")
    # create deep copy of marsh transect because the function alters marsh_transect internally so we would initialize
    # the bmft with the results of the casc (I think)
    marsh_transect = np.load("marsh_transect_test.npy")

    marsh_transect2 = copy.deepcopy(marsh_transect)
    msl = 0
    C_e = 0.05
    OCb = 0
    numiterations = 500
    P = 12.5 * 3600 * 1
    ws = 0.05 * 10 ** (-3)
    n_tidal_cycles = 365 * (24 / 12.5)
    Bmax = 2500
    Dmin = 0
    Dmax = 1
    rhoo = 85
    rhos = 2000
    tidal_amplitude = 0.7
    tidal_range = tidal_amplitude * 2
    plot=False
    accretion_method = 1  # has to be 1 for this test to pass since that is the same method as barrierbmft

    # marsh accretion cascade version
    marshelevation_casc, accretion_casc, organic_autoch_casc, _, _ = evolve_cascade(
        marshelevation=marsh_transect,
        msl=msl,
        C_e=C_e,
        OCb=OCb,
        tr=tidal_range,
        numiterations=numiterations,
        P=P,
        ws=ws,
        timestep=n_tidal_cycles,
        Bmax=Bmax*100,
        Dmin=Dmin,
        Dmax=Dmax,
        rhoo=rhoo,
        rhos=rhos,
        plot=plot,
        min_dep_method=accretion_method,
        coeff=-0.002
        )

    # marsh accretion bmft version
    marshelevation_bmft, organic_autoch_bmft, _, _, _, _, _, accretion_bmft, _ = evolve_bmft(
        marshelevation=marsh_transect2,
        msl=msl,
        C_e=C_e,
        OCb=OCb,
        tr=tidal_range,
        numiterations=numiterations,
        P=P,
        dt=P/numiterations,
        ws=ws,
        timestep=n_tidal_cycles,
        BMax=Bmax,
        Dmin=Dmin,
        Dmax=Dmax,
        rhoo=rhoo,
        rhos=rhos,
        plot=plot,
        )

    # assert_array_almost_equal(marshelevation_casc, marshelevation_bmft)  # had to comment this out bc the sediment
    # deposition is going to be different since we use 10mx10m cells rather than 1mx1m. so we add 10 m to the decay
    # equation each cell versus only 1 m in the original version
    assert_array_almost_equal(organic_autoch_casc/100, organic_autoch_bmft, decimal=2)


@pytest.mark.parametrize("model_year", [1, 4])
def test_decompose(model_year, datadir):
    """
    test to make sure the marsh decomposition function behaves the same as the barrierbmft decompose function
    """
    for data_file in datadir.iterdir():
        shutil.copy(data_file, ".")

    marsh_transect = np.load("marsh_transect_test.npy")
    if model_year == 1:
        marsh_elev = np.zeros([2, len(marsh_transect)])
        marsh_elev[1, :] = copy.deepcopy(marsh_transect)
        autoch_values = np.random.rand(2, len(marsh_transect)) * 1000
        autoch_values_initial = copy.deepcopy(autoch_values)
    elif model_year == 4:
        marsh_elev = np.zeros([5, len(marsh_transect)])
        marsh_elev[1, :] = copy.deepcopy(marsh_transect)
        for row in range(2,5):
            marsh_elev[row, :] = marsh_elev[row-1,:] + 0.1  # just add 0.1 meters for each year
        autoch_values = np.random.rand(5, len(marsh_transect)) * 1000
        autoch_values_initial = copy.deepcopy(autoch_values)
    x_m = 0
    mui = 0.4
    mki = 0.1
    rhoo = 85

    # marsh decomposition cascade
    marsh_transect, compaction_casc, organic_dep_autoch_casc = decomp_cascade(
        x_m=x_m,
        x_f=len(marsh_transect)-1,
        yr=model_year,
        organic_dep_autoch=autoch_values*100,  # since we have larger cell sizes, if we use 100x the OM, it will produce the same change in elevation as bmft
        elevation=marsh_elev,
        B=len(marsh_transect),
        mui=mui,
        mki=mki,
        rhoo=rhoo,
        )
    elevation_casc = copy.deepcopy(marsh_elev)

    # DO NOT RE-GENERATE AUTOCH VALUES, THEY MUST BE THE SAME AS ABOVE, SO USE THE autoch_values_initial VARIABLE
    marsh_transect = np.load("marsh_transect_test.npy")
    if model_year == 1:
        marsh_elev = np.zeros([2, len(marsh_transect)])
        marsh_elev[1, :] = copy.deepcopy(marsh_transect)
    elif model_year == 4:
        marsh_elev = np.zeros([5, len(marsh_transect)])
        marsh_elev[1, :] = copy.deepcopy(marsh_transect)
        for row in range(2,5):
            marsh_elev[row, :] = marsh_elev[row-1,:] + 0.1  # just add 0.1 meters for each year

    # marsh decomposition bmft
    compaction_bmft, _, organic_dep_autoch_bmft = decomp_bmft(
        x_m=x_m,
        x_f=len(marsh_transect),
        yr=model_year,
        organic_dep_autoch=autoch_values_initial,
        elevation=marsh_elev,
        B=len(marsh_transect),
        mui=mui,
        mki=mki,
        rhoo=rhoo,
        )
    marsh_elev[model_year] = marsh_elev[model_year] - compaction_bmft
    elevation_bmft = marsh_elev

    assert_array_almost_equal(elevation_casc, elevation_bmft)
    assert_array_almost_equal(compaction_casc, compaction_bmft)


# ----------------------------------------------------------------------------------------------------
# --------------------------------------- test the marsh class ---------------------------------------
# ----------------------------------------------------------------------------------------------------
def run_marsh_dynamics(model_domain, cols, width, time=5, bmax=2500, mui=0.4, mki=0.1):

    # initialize the class
    marsh_class = Marsh(
        RSLR=0.012,  # this will get replaced with cascade: self._sea_level_rise_rate which is in m/yr
        C_e=0.05,
        OCb=0,
        numiterations=500,
        P=12.5 * 3600 * 1,
        ws=0.05 * 10 ** (-3),
        n_tidal_cycles=365 * (24 / 12.5),
        Bmax=bmax,
        Dmin=0,
        Dmax=1,
        rhoo=85,
        rhos=2000,
        mui=mui,
        mki=mki,
        m_min=-0.3,
        m_max=0,
        time_step_count=time,
        alongshore_length=cols,
        tidal_amplitude=0.7,
        initial_width=width,
        mineral_sed_decay_coeff=-0.002
        )

    # run the time loop/update function
    for time_step in range(marsh_class._nt):
        print("\r", "Time Step: ", time_step + 1, end="")
        marsh_class.update(
            interior_domain=model_domain,  # this will be the b3d interior domain at the time step
            model_year=time_step,
            shoreline_changeTS=np.zeros(marsh_class._nt)  # there is no shoreline change since there is no cascade/b3d
            )
        model_domain = marsh_class._marsh_elevation[time_step]

    return marsh_class, model_domain


def test_domain_orientation():
    """
    we have to convert the domain from dam MHW to m MSL which requires many flips and edits
    this test checks to make sure that the input domain orientation matches the output domain orientation
    """
    input_domain_values = np.linspace(0.5, 1, 5)  # dam MHW (high enough values that no accretion/erosion occurs)
    input_domain = np.zeros([2, 5])
    input_domain[0, :] = input_domain_values
    input_domain[1, :] = input_domain_values + 0.5
    n_cols = np.shape(input_domain)[1]
    init_width = np.shape(input_domain)[0]
    expected_domain = copy.deepcopy(input_domain)  # what we expect it to be

    model_duration = 3

    # function includes class initialization and time loop
    marsh_class, input_domain = run_marsh_dynamics(
        model_domain=input_domain,
        cols=n_cols,
        time=model_duration,
        width=init_width,
        )

    assert_array_almost_equal(expected_domain, input_domain)


def test_marsh_accretion():
    """
    check that the net change from accretion and erosion match the difference in domain elevation from the beginning
    and end of the module
    """
    input_domain = np.ones([7, 3]) * -0.05  # dam MHW
    input_domain[0, :] = -0.3  # first row water
    input_domain[-1, :] = -0.3  # last row water
    input_domain[3,1] = -0.3  # middle column has a water cell in the range of marsh cells
    n_cols = np.shape(input_domain)[1]
    init_width = np.shape(input_domain)[0]

    model_duration = 3

    # function includes class initialization and time loop
    marsh_class, input_domain = run_marsh_dynamics(
        model_domain=input_domain,
        cols=n_cols,
        time=model_duration,
        width=init_width,
        )

    for y in range(model_duration):
        marsh_accretion = marsh_class._accretion_TS[y]  # [m] accretion for this ib3d this year, dam MHW
        marsh_compaction = marsh_class._compaction_TS[y]  # [m] compaction for this ib3d this year, dam MHW
        net_elev_change = marsh_accretion - marsh_compaction  # [m]
        # another test of net change - dam
        pre_elev = marsh_class._pre_marsh_elev[y]
        post_elev = marsh_class._marsh_elevation[y]
        dif = (post_elev - pre_elev) * 10
        assert_array_almost_equal(net_elev_change, dif)


# ----------------------------------------------------------------------------------------------------------
# --------------------------------------- test CASCADE incorporation ---------------------------------------
# ----------------------------------------------------------------------------------------------------------
def test_initialization(datadir):
    """
    test to see if overlapping variables are initialized the same way
    variables we care about:
    - msl
    - RSLR
    - duration
    - tmax
    - SL
    """
    for data_file in datadir.iterdir():
        shutil.copy(data_file, ".")

    model_duration = 10
    slr_m_yr = 0.04
    slr_mm_yr = slr_m_yr * 1000

    # cascade init
    casc = Cascade(
        datadir=".",
        time_step_count=model_duration,
        sea_level_rise_rate=slr_m_yr,
        parameter_file="barrier3d-default-parameters.yaml",
        marsh_module=True,
        alongshore_section_count=1
        )
    casc_RSLR = casc._sea_level_rise_rate   # m/yr
    casc_b3d_RSLR = casc.barrier3d[0].RSLR  # dam/yr for barrier3d variables
    casc_marsh_RSLR = casc.marsh[0]._RSLR   # m/yr but only one value, not an array. used to create marsh msl array
    casc_marsh_msl = casc.marsh[0]._msl     # m
    casc_b3d_tmax = casc.barrier3d[0].TMAX
    casc_marsh_tmax = casc.marsh[0]._nt
    casc_dur = casc._nt
    casc_b3d_SL = casc.barrier3d[0].SL

    # barrierbmft init
    barrierbmft = BarrierBMFT(
        time_step_count=model_duration,
        relative_sea_level_rise=slr_mm_yr,  # mm/yr
        parameter_file="barrier3d-parameters.yaml",
        )
    # barrierbmft creates historic data, so we only want to look at the sizes and values of the model duration
    start = barrierbmft.bmftc.startyear
    bmft_b3d_RSLR = barrierbmft.barrier3d.model.RSLR[0:-1]  # dam/yr, RSLR is initialized to dur + 1 for some reason...
    bmft_msl = barrierbmft.bmftc.msl[start:]                # m
    bmft_b3d_tmax = barrierbmft.barrier3d.model.TMAX
    bmft_dur = barrierbmft.bmftc.dur
    bmft_b3d_SL = barrierbmft.barrier3d.model.SL

    # tests
    assert_array_almost_equal(casc_RSLR, casc_marsh_RSLR)      # check that marsh is same as cascade
    assert_array_almost_equal(casc_b3d_RSLR, bmft_b3d_RSLR)    # check that b3ds are equal
    assert_array_almost_equal(casc_marsh_msl, bmft_msl)        # check that marsh msl is initialized the same as bmft msl
    assert_array_almost_equal(casc_marsh_tmax, bmft_b3d_tmax)  # check to make sure durations are the same
    assert_array_almost_equal(casc_b3d_tmax, bmft_b3d_tmax)    # check to make sure durations are the same
    assert_array_almost_equal(casc_dur, bmft_dur)              # check to make sure durations are the same
    assert_array_almost_equal(casc_b3d_SL, bmft_b3d_SL)        # check to make sure sea levels are the same (always 0)

def test_casc_run(datadir):
    """
    test to make sure the marsh is doing something!
    run cascade with and without marsh and compare final elevations
    """
    for data_file in datadir.iterdir():
        shutil.copy(data_file, ".")

    datadir = "."
    min_dune_r = 0.05
    max_dune_r = 0.45
    beach_slope = 0.06
    model_duration = 3
    slr_m_yr = 0.04

    overwash_storm = "cascade-default-storms.npy"

    # marsh class on
    cascade_marsh = Cascade(
        datadir,
        name="marsh_run",
        elevation_file=f"marsh_domain_test3.npy",
        dune_file=f"marsh_dunes_test3.npy",
        parameter_file="marsh-default-parameters.yaml",
        storm_file=overwash_storm,
        num_cores=1,  # cascade can run in parallel, can never specify more cores than that
        roadway_management_module=False,
        alongshore_transport_module=False,
        beach_nourishment_module=False,
        community_economics_module=False,
        outwash_module=False,
        marsh_module=True,
        alongshore_section_count=1,
        time_step_count=model_duration,
        # ---------- for BRIE and Barrier3D --------------- #
        beta=beach_slope,
        sea_level_rise_rate=slr_m_yr,
        min_dune_growth_rate=min_dune_r,
        max_dune_growth_rate=max_dune_r,
        # --------------- marsh dynamics -----------------------------------
        SSCb=0.05,
        organic_content_bay=0,
        numiterations=500,
        tidal_period=12.5,
        settling_velocity=0.05 * 10 ** (-3),
        max_biomass=2500,
        min_depth_veg_growth=0,
        density_organic_matter=85,
        density_sediment=2000,
        max_depth_decomp=0.4,
        decomp_coeff=0.1,
        min_elev_marsh=-0.3,
        max_elev_marsh=0,
        tidal_amplitude=0.7,

        )

    # run the time loop/update function
    for time_step in range(cascade_marsh._nt - 1):
        print("\r", "Time Step: ", time_step + 1, end="")
        cascade_marsh.update()
        if cascade_marsh.b3d_break:
            break


    # run normal - marsh class off
    cascade = Cascade(
        datadir,
        name="overwash_only",
        elevation_file=f"marsh_domain_test3.npy",
        dune_file=f"marsh_dunes_test3.npy",
        parameter_file="marsh-default-parameters.yaml",
        storm_file=overwash_storm,
        num_cores=1,  # cascade can run in parallel, can never specify more cores than that
        roadway_management_module=False,
        alongshore_transport_module=False,
        beach_nourishment_module=False,
        community_economics_module=False,
        outwash_module=False,
        marsh_module=False,
        alongshore_section_count=1,
        time_step_count=model_duration,
        # ---------- for BRIE and Barrier3D --------------- #
        beta=beach_slope,
        sea_level_rise_rate=slr_m_yr,
        min_dune_growth_rate=min_dune_r,
        max_dune_growth_rate=max_dune_r,
        )

    # run the time loop/update function
    for time_step in range(cascade._nt - 1):
        print("\r", "Time Step: ", time_step + 1, end="")
        cascade.update()
        if cascade.b3d_break:
            break

    # final domains should be different!
    casc_marsh_domain = cascade_marsh.barrier3d[0].InteriorDomain
    casc_domain = cascade.barrier3d[0].InteriorDomain
    dif = casc_marsh_domain - casc_domain
    # they should be different!!
    assert not np.array_equal(casc_marsh_domain, casc_domain)
    assert np.any(dif)  # dif should have non-zero values

def test_casc_accretion_erosion(datadir):
    """
    test to make sure we are still changing the correct cells
    only cells identified as marsh should be changing elevation after applying marsh dynamics
    """
    for data_file in datadir.iterdir():
        shutil.copy(data_file, ".")

    datadir = "."
    min_dune_r = 0.05
    max_dune_r = 0.45
    beach_slope = 0.06
    model_duration = 30
    slr_m_yr = 0.004
    berm_elev = 1.95  # m NAVD88
    MHW = 0.421
    accretion_method = 2

    overwash_storm = "cascade-default-storms.npy"

    # marsh class on
    cascade_marsh = Cascade(
        datadir,
        name="marsh_run",
        elevation_file=f"marsh_domain_test2_short.npy",
        dune_file=f"marsh_dunes_test3.npy",
        parameter_file="marsh-default-parameters.yaml",
        storm_file=overwash_storm,
        marsh_module=True,
        alongshore_section_count=1,
        time_step_count=model_duration,
        # ---------- for BRIE and Barrier3D --------------- #
        beta=beach_slope,
        sea_level_rise_rate=slr_m_yr,
        min_dune_growth_rate=min_dune_r,
        max_dune_growth_rate=max_dune_r,
        berm_elevation=berm_elev,
        MHW=MHW,
        # --------------- marsh dynamics -----------------------------------
        min_depth_veg_growth=0,
        max_depth_decomp=0.4,
        min_elev_marsh=-0.3,
        max_elev_marsh=0,
        accretion_method=accretion_method
        )

    # run the time loop/update function
    for time_step in range(cascade_marsh._nt - 1):
        print("\r", "Time Step: ", time_step + 1, end="")
        cascade_marsh.update()
        if cascade_marsh.b3d_break:
            break
        if time_step > 0:
            # marsh class stores pre and post marsh elevations in dam MHW
            pre_elev = cascade_marsh.marsh[0]._pre_marsh_elev[time_step]
            post_elev = cascade_marsh.marsh[0]._marsh_elevation[time_step]
            # non marsh cells should not change during marsh processes
            non_marsh_cells = cascade_marsh.marsh[0]._non_marsh_cells[time_step]  # tuple of rows, cols
            assert_array_almost_equal(post_elev[non_marsh_cells], pre_elev[non_marsh_cells])  # actual, desired


def test_marsh_accretion_erosion(datadir):
    for data_file in datadir.iterdir():
        shutil.copy(data_file, ".")

    # min and max marsh elevations in dam MHW
    test_domain = np.load("marsh_domain_test2_short.npy")  # dam MHW
    n_cols = np.shape(test_domain)[1]
    width = np.shape(test_domain)[0]

    # set model duration
    model_duration = 30  # yrs
    shoreline_change = np.zeros(model_duration)
    accretion_method = 2

    # initialize the class
    marsh_class = Marsh(
        RSLR=0.05,  # this will get replaced with cascade: self._sea_level_rise_rate which is in m/yr
        C_e=0.05,
        OCb=0,
        numiterations=500,
        P=12.5 * 3600 * 1,
        ws=0.05 * 10 ** (-3),
        n_tidal_cycles=365 * (24 / 12.5),
        Bmax=2500,
        Dmin=0,
        Dmax=0.4,
        rhoo=85,
        rhos=2000,
        mui=0.4,
        mki=0.1,
        m_min=-0.3,
        m_max=0,
        time_step_count=model_duration,
        alongshore_length=n_cols,
        tidal_amplitude=0.7,
        initial_width=width,
        accretion_method=accretion_method,
        mineral_sed_decay_coeff=-0.002
    )

    # run the time loop/update function
    for time_step in range(marsh_class._nt):
        print("\r", "Time Step: ", time_step + 1, end="")
        test_domain = marsh_class.update(
            interior_domain=test_domain,  # this will be the b3d interior domain at the time step
            model_year=time_step,
            shoreline_changeTS=shoreline_change
        )
        # marsh class stores pre and post marsh elevations in dam MHW
        pre_elev = marsh_class._pre_marsh_elev[time_step]
        post_elev = marsh_class._marsh_elevation[time_step]
        non_marsh_cells = marsh_class._non_marsh_cells[time_step]
        assert_array_almost_equal(post_elev[non_marsh_cells], pre_elev[non_marsh_cells])  # actual, desired


test_array1 = np.load("tests/test_marsh_dynamics/test_decomp_sc.npy")
test_array2 = np.load("tests/test_marsh_dynamics/test_decomp_marsh.npy")
test_array3 = np.load("tests/test_marsh_dynamics/test_decomp_both.npy")
sc1 = [0, -2, 1, 2, -2, 4, 0]  # shoreline change and both
sc2 = [0, 0, 0, 0, 0, 0, 0]  # marsh changes
@pytest.mark.parametrize("test_array, sc", [(test_array1, sc1), (test_array2, sc2), (test_array3, sc1)])
def test_decomp_arrays(test_array, sc):
    # initial width
    width = np.count_nonzero(~np.isnan(test_array[0]))
    # remaining input variables
    model_duration = np.shape(test_array)[0]  # yrs
    shoreline_change=sc
    column=0

    # initialize the class
    marsh_class = Marsh(
        RSLR=0.05,  # this will get replaced with cascade: self._sea_level_rise_rate which is in m/yr
        C_e=0.05,
        OCb=0,
        numiterations=500,
        P=12.5 * 3600 * 1,
        ws=0.05 * 10 ** (-3),
        n_tidal_cycles=365 * (24 / 12.5),
        Bmax=2500,
        Dmin=0,
        Dmax=0.4,
        rhoo=85,
        rhos=2000,
        mui=0.4,
        mki=0.1,
        m_min=-0.3,
        m_max=0,
        time_step_count=model_duration,
        alongshore_length=1,
        tidal_amplitude=0.7,
        initial_width=width,
        mineral_sed_decay_coeff=-0.002
    )

    # create the yearly decomp array 1 year at a time as would happen in marsh dynamics
    for t in range(model_duration):
        transect = test_array[t]
        transect = transect[~np.isnan(transect)]  # this is what the transect would actually look like coming from cascade
        barrier_width = len(transect)

        shift_marsh = adjust_decomp_array_size(
            self=marsh_class,
            interior_transect=transect,
            sc_TS=shoreline_change,
            year=t,
            c=column)

        # add year 0 elevation to yearly decomposition elevation array
        if t == 0:
            marsh_class._yearly_decomp_elev_TS[column][0, 0:barrier_width+shift_marsh] = copy.deepcopy(
                transect)  # set the first row to the initial transect elevation

        # manually set start and end marsh cell
        start_marsh_cell = 0  # these are in reference to the transect, not the decomp arrays
        end_marsh_cell = len(transect) - 1

        # add this model year's transect, which should align correctly
        marsh_class._yearly_decomp_elev_TS[column][t, start_marsh_cell+shift_marsh:end_marsh_cell+shift_marsh+1] = copy.deepcopy(
            transect)  # m MSL

    assert_array_almost_equal(marsh_class._yearly_decomp_elev_TS[column], test_array)


# this test uses same parameterization as the one above it (test_decomp_arrays)
@pytest.mark.parametrize("test_array, sc", [(test_array1, sc1), (test_array2, sc2), (test_array3, sc1)])
def test_decomposition_shift(test_array, sc):
    # initial width
    width = np.count_nonzero(~np.isnan(test_array[0]))
    # remaining input variables
    model_duration = np.shape(test_array)[0]  # yrs
    shoreline_change=sc
    column=0

    # initialize the class
    marsh_class = Marsh(
        RSLR=0.05,  # this will get replaced with cascade: self._sea_level_rise_rate which is in m/yr
        C_e=0.05,
        OCb=0,
        numiterations=500,
        P=12.5 * 3600 * 1,
        ws=0.05 * 10 ** (-3),
        n_tidal_cycles=365 * (24 / 12.5),
        Bmax=2500,
        Dmin=0,
        Dmax=0.4,
        rhoo=85,
        rhos=2000,
        mui=0.4,
        mki=0.1,
        m_min=-0.3,
        m_max=0,
        time_step_count=model_duration,
        alongshore_length=1,
        tidal_amplitude=0.7,
        initial_width=width,
        mineral_sed_decay_coeff=-0.002
    )

    # create the yearly decomp array 1 year at a time as would happen in marsh dynamics
    for t in range(model_duration):
        transect = test_array[t]
        transect = transect[~np.isnan(transect)]  # this is what the transect would actually look like coming from cascade
        barrier_width = len(transect)

        shift_marsh = adjust_decomp_array_size(
            self=marsh_class,
            interior_transect=transect,
            sc_TS=shoreline_change,
            year=t,
            c=column)

        # add year 0 elevation to yearly decomposition elevation array
        if t == 0:
            marsh_class._yearly_decomp_elev_TS[column][0, 0:barrier_width+shift_marsh] = copy.deepcopy(
                transect)  # set the first row to the initial transect elevation

        # manually set start and end marsh cell
        start_marsh_cell = 0  # these are in reference to the transect, not the decomp arrays
        end_marsh_cell = len(transect) - 1

        # add this model year's transect, which should align correctly
        marsh_class._yearly_decomp_elev_TS[column][t, start_marsh_cell+shift_marsh:end_marsh_cell+shift_marsh+1] = copy.deepcopy(
            transect)  # m MSL
        marsh_class._yearly_organic_autoch_TS[column][
            t, start_marsh_cell + shift_marsh:end_marsh_cell + shift_marsh + 1] = 10000  # just assign value to this

        # test compaction to make sure the correct cells are changing
        # manually choose the "marsh" cells which will be the only cells that change
        xm = 1
        xf = 4
        marsh_transect, compaction, _ = decomp_cascade(
            x_m=xm,
            x_f=xf,
            yr=t,
            organic_dep_autoch=marsh_class._yearly_organic_autoch_TS[column],
            elevation=marsh_class._yearly_decomp_elev_TS[column],
            B=len(transect),
            mui=marsh_class._mui,
            mki=marsh_class._mki,
            rhoo=marsh_class._rhoo,
            shift_cells=shift_marsh
        )

        # the only cells that should have changed elevation are between x_m to x_f
        assert np.all(compaction[0:xm]==0) and np.all(compaction[xf+1:]==0)
        assert np.all(marsh_class._yearly_decomp_elev_TS[column][t, shift_marsh:xm+shift_marsh] == 1)
        assert np.all(marsh_class._yearly_decomp_elev_TS[column][t, xf+shift_marsh+1:len(transect)] == 1)
        assert np.all(marsh_class._yearly_organic_autoch_TS[column][t, shift_marsh:xm+shift_marsh] == 10000)
        assert np.all(marsh_class._yearly_organic_autoch_TS[column][t, xf+shift_marsh+1:len(transect)] == 10000)


test_array1 = np.zeros([10,10])
test_array2 = np.ones([10,10])
test_array3 = np.random.uniform(low=0, high=1, size=(10,10))
@pytest.mark.parametrize("initial_elev", [test_array1, test_array2, test_array3])
def test_thin_layer_placement(initial_elev):
    min_tlp = 0.1
    max_tlp = 0.5
    updated_elev = thin_layer_placement(
        full_int_domain=copy.deepcopy(initial_elev),
        min_TLP_elev=min_tlp,
        max_TLP_elev=max_tlp
    )
    # all elevs (originally less than max TLP) should be between min and max
    orig_low_cells = updated_elev[initial_elev < max_tlp]
    new_low_cells = updated_elev[updated_elev < max_tlp]
    if len(orig_low_cells) > 0:
        assert np.min(new_low_cells) >= min_tlp and np.max(new_low_cells) <= max_tlp
    # higher elevs (originally greater than max TLP) should be unchanged
    orig_high_cells = initial_elev[initial_elev > max_tlp]
    new_high_cells = updated_elev[updated_elev > max_tlp]
    if len(orig_high_cells)>0:
        assert_array_almost_equal(orig_high_cells, new_high_cells)


# def test_dredge(datadir):
#     """
#     run cascade with dredging turned on and make sure the barrier never widens
#     :return:
#     """
#     for data_file in datadir.iterdir():
#         shutil.copy(data_file, ".")
#
#     datadir = "."
#     min_dune_r = 0.05
#     max_dune_r = 0.45
#     beach_slope = 0.06
#     model_duration = 30
#     slr_m_yr = 0.004
#     berm_elev = 2.00 # m NAVD88
#     MHW = 0.421
#
#     overwash_storm = "cascade-default-storms.npy"
#
#     # marsh class on
#     dredge_casc = Cascade(
#         datadir,
#         name="dredge_run",
#         elevation_file=f"domain_11_interior_2014_short.npy",
#         dune_file=f"domain_11_dunes_2014_doubled.npy",
#         parameter_file="marsh-default-parameters.yaml",
#         storm_file=overwash_storm,
#         marsh_module=False,
#         alongshore_section_count=1,
#         time_step_count=model_duration,
#         # ---------- for BRIE and Barrier3D --------------- #
#         beta=beach_slope,
#         sea_level_rise_rate=slr_m_yr,
#         min_dune_growth_rate=min_dune_r,
#         max_dune_growth_rate=max_dune_r,
#         berm_elevation=berm_elev,
#         MHW=MHW,
#         # dredge
#         dredge_on=True
#         )
#     # run the time loop/update function
#     for time_step in range(dredge_casc._nt - 1):
#         print("\r", "Time Step: ", time_step + 1, end="")
#         dredge_casc.update()
#         if dredge_casc.b3d_break:
#             break
#
#     # check that the final barrier width is equal or smaller than the beginning
#     for ib3d in range(dredge_casc._ny):
#         initial_width = np.shape(dredge_casc.barrier3d[ib3d].DomainTS[0])[0]
#         expected_width = initial_width + sum(dredge_casc.barrier3d[ib3d].ShorelineChangeTS)
#         actual_width = np.shape(dredge_casc.barrier3d[ib3d].InteriorDomain)[0]
#         assert actual_width <= expected_width
