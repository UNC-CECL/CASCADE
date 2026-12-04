import shutil
from copy import deepcopy
from types import SimpleNamespace

import numpy as np
import pytest
from numpy.testing import assert_array_almost_equal

from cascade import Cascade
from cascade.beach_dune_manager import (
    beach_width_dune_dynamics as beach_manager_beach_width_dune_dynamics,
)
from cascade.beach_dune_manager import filter_overwash
from cascade.beach_dune_manager import shoreface_nourishment
from cascade.roadway_manager import (
    beach_width_dune_dynamics as roadway_beach_width_dune_dynamics,
)
from cascade.roadway_manager import bulldoze
from cascade.roadway_manager import rebuild_dunes
from cascade.roadway_manager import RoadwayManager
from cascade.roadway_manager import road_relocation_checks
from cascade.roadway_manager import set_growth_parameters
from cascade.roadway_manager import (
    shoreface_nourishment as roadway_shoreface_nourishment,
)


def _initial_beach_width(width, time_step_count):
    """The beach-width list the managers take since 2026-10-15 (Roya, 95951913): the initial width in year 0,
    blank after, as RoadwayManager built it from initial_beach_width before."""
    return [width] + [np.nan] * (time_step_count - 1)


NT = 180


def relocation_test_barrier(average_width_m=100.0, dune_migration_m=0.0):
    """Create the minimum Barrier3D state needed for a manager update."""

    states = 4
    alongshore = 5
    interior = np.full((12, alongshore), 0.2)
    dunes = np.full((states, alongshore, 2), 0.4)
    domain_ts = np.empty(states, dtype=object)
    for index in range(states):
        domain_ts[index] = interior.copy()
    return SimpleNamespace(
        time_index=2,
        growthparam=np.full((1, alongshore), 0.5),
        InteriorDomain=interior,
        DuneDomain=dunes,
        h_b_TS=[0.2, 0.2],
        InteriorWidth_AvgTS=[average_width_m / 10.0],
        ShorelineChangeTS=np.array([0.0, dune_migration_m / 10.0, 0.0, 0.0]),
        RSLR=np.zeros(states),
        BermEl=0.1,
        SL=0.0,
        Dmax=0.5,
        DomainTS=domain_ts,
        x_s=100.0,
        x_t=0.0,
        x_s_TS=[100.0, 100.0],
        x_b_TS=[114.0, 114.0],
        s_sf_TS=[0.01, 0.01],
        DShoreface=1.0,
        dune_migration_on=True,
        SCRagg=np.zeros(states),
    )


def test_relocation_diagnostic_series_start_false():
    roadway = RoadwayManager(time_step_count=4, beach_width=_initial_beach_width(30, 4))

    assert not roadway.triggered_relocation_TS.any()
    assert not roadway.relocation_incomplete_TS.any()
    assert not roadway.historical_relocation_requested_TS.any()
    assert not roadway.forced_relocation_TS.any()


def test_natural_relocation_sets_only_triggered_series():
    roadway = RoadwayManager(
        road_width=10,
        road_setback=5,
        time_step_count=4,
        beach_width=_initial_beach_width(30, 4),
    )
    barrier = relocation_test_barrier(dune_migration_m=-10.0)

    roadway.update(barrier, trigger_dune_knockdown=False)

    event_index = barrier.time_index - 1
    assert roadway.triggered_relocation_TS[event_index]
    assert not roadway.relocation_incomplete_TS[event_index]
    assert not roadway.historical_relocation_requested_TS[event_index]
    assert not roadway.forced_relocation_TS[event_index]


def test_historical_request_sets_requested_and_forced_after_success():
    roadway = RoadwayManager(
        road_width=10,
        road_setback=5,
        time_step_count=4,
        beach_width=_initial_beach_width(30, 4),
    )
    barrier = relocation_test_barrier()
    roadway.request_forced_relocation(30.0)

    roadway.update(barrier, trigger_dune_knockdown=False)

    event_index = barrier.time_index - 1
    assert not roadway.triggered_relocation_TS[event_index]
    assert not roadway.relocation_incomplete_TS[event_index]
    assert roadway.historical_relocation_requested_TS[event_index]
    assert roadway.forced_relocation_TS[event_index]
    assert roadway._road_setback_TS[event_index] == pytest.approx(30.0)
    assert not roadway._historical_relocation_requested


def test_historical_request_is_incomplete_when_original_width_check_fails():
    roadway = RoadwayManager(
        road_width=10,
        road_setback=5,
        time_step_count=4,
        beach_width=_initial_beach_width(30, 4),
    )
    barrier = relocation_test_barrier(average_width_m=40.0)
    roadway.request_historical_relocation(30.0)

    roadway.update(barrier, trigger_dune_knockdown=False)

    event_index = barrier.time_index - 1
    assert not roadway.triggered_relocation_TS[event_index]
    assert roadway.relocation_incomplete_TS[event_index]
    assert roadway.historical_relocation_requested_TS[event_index]
    assert not roadway.forced_relocation_TS[event_index]
    assert roadway.relocation_break


def test_historical_request_is_incomplete_when_destination_grade_fails():
    roadway = RoadwayManager(
        road_width=10,
        road_setback=5,
        time_step_count=4,
        beach_width=_initial_beach_width(30, 4),
    )
    barrier = relocation_test_barrier()
    barrier.InteriorDomain[3, :] = 0.0
    barrier.DomainTS[1] = barrier.InteriorDomain.copy()
    roadway.request_forced_relocation(30.0)

    roadway.update(barrier, trigger_dune_knockdown=False)

    event_index = barrier.time_index - 1
    assert not roadway.triggered_relocation_TS[event_index]
    assert roadway.relocation_incomplete_TS[event_index]
    assert roadway.historical_relocation_requested_TS[event_index]
    assert not roadway.forced_relocation_TS[event_index]
    assert roadway.drown_break


def test_forced_relocation_helper_keeps_original_width_check():
    successful = road_relocation_checks(
        time_index=2,
        dune_migrated=0.0,
        road_setback=5.0,
        road_relocation_setback=30.0,
        road_relocation_width=10.0,
        average_barrier_width=100.0,
        forced_relocation=True,
    )
    incomplete = road_relocation_checks(
        time_index=2,
        dune_migrated=0.0,
        road_setback=5.0,
        road_relocation_setback=30.0,
        road_relocation_width=10.0,
        average_barrier_width=40.0,
        forced_relocation=True,
    )

    assert successful == (1, 30.0, 0)
    assert incomplete == (1, 5.0, 1)


@pytest.mark.parametrize(
    "historical_volume_m3_per_m",
    [
        pytest.param(431200.0 / 500.0, id="domain-114-1992"),
        pytest.param(49146.6667 / 500.0, id="domain-116-1992"),
        pytest.param(102954.25 / 500.0, id="domain-111-2003"),
        pytest.param(74972.4 / 500.0, id="domain-115-2004"),
    ],
)
def test_roadway_shoreface_function_matches_beach_manager(
    historical_volume_m3_per_m,
):
    arguments = {
        "x_s": 100.0,
        "x_t": 0.0,
        "nourishment_volume": historical_volume_m3_per_m / 100.0,
        "average_barrier_height": 0.2,
        "shoreface_depth": 1.0,
        "beach_width": 3.0,
    }

    beach_manager_result = shoreface_nourishment(**arguments)
    roadway_result = roadway_shoreface_nourishment(**arguments)

    np.testing.assert_array_equal(roadway_result, beach_manager_result)


@pytest.mark.parametrize("current_beach_width", [-5.0, 15.0])
def test_roadway_beach_width_function_matches_beach_manager(
    current_beach_width,
):
    beach_manager_barrier = relocation_test_barrier()
    beach_manager_barrier.x_s = 100.25
    roadway_barrier = deepcopy(beach_manager_barrier)
    arguments = {
        "current_beach_width": current_beach_width,
        "beach_width_last_year": 30.0,
        "beach_width_threshold": 0.0,
        "time_index": 2,
    }

    beach_manager_result = beach_manager_beach_width_dune_dynamics(
        barrier3d=beach_manager_barrier,
        **arguments,
    )
    roadway_result = roadway_beach_width_dune_dynamics(
        barrier3d=roadway_barrier,
        **arguments,
    )

    assert roadway_result == beach_manager_result
    assert roadway_barrier.dune_migration_on == (
        beach_manager_barrier.dune_migration_on
    )
    np.testing.assert_array_equal(roadway_barrier.SCRagg, beach_manager_barrier.SCRagg)


def test_roadway_no_nourishment_preserves_original_dune_migration():
    roadway = RoadwayManager(
        road_width=10,
        road_setback=5,
        time_step_count=4,
        beach_width=_initial_beach_width(30.0, 4),
    )
    barrier = relocation_test_barrier()

    roadway.update(barrier, trigger_dune_knockdown=False)

    event_index = barrier.time_index - 1
    assert not roadway.beach_management_active
    assert roadway.beach_width[event_index] == pytest.approx(30.0)
    assert barrier.dune_migration_on
    assert not roadway.nourishment_TS[event_index]


def test_roadway_manual_nourishment_matches_beach_dune_manager_formula():
    volume = 100.0
    roadway = RoadwayManager(
        road_width=10,
        road_setback=5,
        time_step_count=4,
        nourishment_volume=volume,
        beach_width=_initial_beach_width(30.0, 4),
    )
    barrier = relocation_test_barrier()
    pre_nourishment_x_s = barrier.x_s

    returned_request = roadway.update(
        barrier,
        trigger_dune_knockdown=False,
        nourish_now=True,
    )
    expected_x_s, expected_s_sf, expected_width_dam = shoreface_nourishment(
        x_s=pre_nourishment_x_s,
        x_t=barrier.x_t,
        nourishment_volume=volume / 100,
        average_barrier_height=barrier.h_b_TS[-1],
        shoreface_depth=barrier.DShoreface,
        beach_width=30.0 / 10,
    )

    event_index = barrier.time_index - 1
    assert returned_request == 0
    assert roadway.beach_management_active
    assert roadway.nourishment_TS[event_index]
    assert roadway.nourishment_volume_TS[event_index] == pytest.approx(volume)
    assert barrier.x_s == pytest.approx(expected_x_s)
    assert barrier.s_sf_TS[-1] == pytest.approx(expected_s_sf)
    assert roadway.beach_width[event_index] == pytest.approx(expected_width_dam * 10)
    assert not barrier.dune_migration_on


def test_roadway_automatic_nourishment_uses_configured_interval():
    roadway = RoadwayManager(
        road_width=10,
        road_setback=5,
        time_step_count=4,
        nourishment_interval=2,
        nourishment_volume=100.0,
        beach_width=_initial_beach_width(30.0, 4),
    )
    barrier = relocation_test_barrier()

    roadway.update(barrier, trigger_dune_knockdown=False)
    assert not roadway.nourishment_TS[1]

    barrier.time_index = 3
    barrier.x_s_TS.append(barrier.x_s)
    roadway.update(barrier, trigger_dune_knockdown=False)

    assert roadway.nourishment_TS[2]
    assert roadway.nourishment_volume_TS[2] == pytest.approx(100.0)
    assert roadway.beach_management_active
    assert not barrier.dune_migration_on


def test_roadway_beach_width_control_starts_after_nourishment():
    roadway = RoadwayManager(
        road_width=10,
        road_setback=5,
        time_step_count=4,
        nourishment_volume=100.0,
        beach_width=_initial_beach_width(30.0, 4),
    )
    barrier = relocation_test_barrier()
    roadway.update(
        barrier,
        trigger_dune_knockdown=False,
        nourish_now=True,
    )
    width_after_nourishment = roadway.beach_width[1]

    barrier.time_index = 3
    barrier.x_s += 1.0
    barrier.x_s_TS.append(barrier.x_s)
    roadway.update(barrier, trigger_dune_knockdown=False)

    assert roadway.beach_width[2] == pytest.approx(width_after_nourishment - 10.0)
    assert not barrier.dune_migration_on


def run_cascade_roadway_dynamics(datadir):
    for data_file in datadir.iterdir():
        shutil.copy(data_file, ".")

    # Roadway width drowned at 178 years, 20.0% of road borders water
    cascade = Cascade(
        ".",
        name="test_roadway_relocation",
        storm_file="StormSeries_1kyrs_VCR_Berm1pt9m_Slope0pt04_01.npy",
        elevation_file="b3d_pt75_3284yrs_low-elevations.csv",
        dune_file="pathways-dunes.npy",
        parameter_file="roadway-parameters.yaml",
        wave_height=1,
        wave_period=7,
        wave_asymmetry=0.8,
        wave_angle_high_fraction=0.2,
        sea_level_rise_rate=0.004,
        sea_level_rise_constant=True,
        background_erosion=0.0,
        alongshore_section_count=1,
        time_step_count=NT,
        min_dune_growth_rate=0.55,
        max_dune_growth_rate=0.95,  # rave = 0.75
        num_cores=1,
        roadway_management_module=True,
        alongshore_transport_module=False,
        beach_nourishment_module=False,
        community_economics_module=False,  # no community dynamics
        # m MHW, average of NC-12 is 1.3 m NAVD88, berm ele is 1.4 m MHW (1.9 m NAVD88)
        road_ele=1.2,
        road_width=20,  # m
        road_setback=20,  # m
        dune_design_elevation=3.2,  # m MHW, rebuild to 2 m dune above the roadway
        # m MHW, allow dune to erode down to 0.5 m above the roadway, v1 = 2.7 m
        dune_minimum_elevation=1.7,
        outwash_module=False,
    )

    for _ in range(NT - 1):
        cascade.update()
        if cascade.b3d_break:
            break

    return cascade


def run_cascade_nourishment_dynamics(datadir):
    for data_file in datadir.iterdir():
        shutil.copy(data_file, ".")

    iB3D = 0
    total_time = 100

    cascade = Cascade(
        ".",
        name="test_shoreline_erosion",
        storm_file="StormSeries_1kyrs_VCR_Berm1pt9m_Slope0pt04_01.npy",
        elevation_file="b3d_pt45_8750yrs_low-elevations.csv",
        dune_file="pathways-dunes.npy",
        parameter_file="nourishment-parameters.yaml",
        wave_height=1,
        wave_period=7,
        wave_asymmetry=0.8,
        wave_angle_high_fraction=0.2,
        sea_level_rise_rate=0.007,
        sea_level_rise_constant=True,
        background_erosion=-1.0,  # m/yr
        alongshore_section_count=1,
        time_step_count=total_time,
        min_dune_growth_rate=0.25,  # average is 0.45, a low dune growth rate
        max_dune_growth_rate=0.65,
        dune_design_elevation=3.7,  # m MHW, rebuild to 2 m dune above the berm
        num_cores=1,
        roadway_management_module=False,
        alongshore_transport_module=False,
        beach_nourishment_module=True,
        community_economics_module=False,  # no community dynamics
        nourishment_interval=10,  # yrs
        nourishment_volume=100,
        overwash_filter=40,
        overwash_to_dune=10,
        outwash_module=False,
    )

    # Loop for 50 years at a 10 year interval, 100 m^3/m and then 50 years at a 20
    # year interval with 300 m^3/m
    nt = 50
    for _ in range(nt - 1):
        cascade.update()
        if cascade.b3d_break:
            break

    # during the CASCADE initialization, the nourishment interval and volume is
    # specified individually for each barrier3d alongshore cell; so to update these
    # values, we need to specify which barrier3d cell we want to modify
    # (here, we only have one cell)
    cascade.nourishment_interval[iB3D] = 20  # increase to 20 years
    cascade.nourishment_volume[iB3D] = 300  # increase to 300 m^3/m

    for _ in range(nt):
        cascade.update()
        if cascade.b3d_break:
            break

    return cascade


def test_bulldoze_volume():
    # bulldoze 1 vertical m of sand from a 20 m wide roadway
    xyz_interior_grid = (
        np.zeros([100, 20]) + 3.0
    )  # units of meters in X (cross-shore) Y (alongshore) Z (vertical)
    yxz_dune_grid = np.zeros([20, 10])  # dune domain is 10 cells (m) wide
    (
        new_dune_domain,
        new_xyz_interior_grid,
        road_overwash_removal,
        roadway_drown,
    ) = bulldoze(
        time_index=1,
        road_ele=2.0,  # in meters
        road_width=20,  # in meters
        road_setback=30,  # in meters
        xyz_interior_grid=xyz_interior_grid,
        yxz_dune_grid=yxz_dune_grid,
        dx=1,
        dy=1,
        dz=1,
        drown_threshold=0,
    )
    # should equal 1 vertical m of overwash removed per road cell (20), summed across
    # the domain [m^3]
    assert road_overwash_removal == np.sum(np.zeros([20]) + (1 * 20))
    # should equal 2 vertical m of accretion
    assert_array_almost_equal(new_dune_domain, np.zeros([20, 10]) + 2)

    # now test that decameters works properly; bulldoze 0.1 vertical decameter of
    # sand from a 2 decameter wide roadway
    # units of decameters in X (cross-shore) Y (alongshore) Z (vertical)
    xyz_interior_grid = np.zeros([100, 20]) + 3.0 / 10
    yxz_dune_grid = np.zeros([20, 2])  # dune domain is 2 cells (m) wide
    (
        new_dune_domain,
        new_xyz_interior_grid,
        road_overwash_removal,
        roadway_drown,
    ) = bulldoze(
        time_index=1,
        road_ele=2.0,  # in meters
        road_width=20,  # in meters
        road_setback=30,  # in meters
        xyz_interior_grid=xyz_interior_grid,
        yxz_dune_grid=yxz_dune_grid,
        dx=10,
        dy=10,
        dz=10,
        drown_threshold=0,
    )
    # should equal 0.1 vertical decameters of overwash removed per road cell (2),
    # summed across the domain [dm^3]
    assert_array_almost_equal(
        road_overwash_removal, np.floor(np.sum(np.zeros([20]) + (0.1 + 0.1)))
    )
    # should equal 0.1 vertical decameter of accretion along each dune cell
    assert_array_almost_equal(new_dune_domain, (np.zeros([20, 2]) + 1 / 10))

    # NOTE: need to make a test that shows unequal overwash volume removed per
    # grid cell and placement on adjacent dunes


def test_rebuild_dunes_interpolation():
    yxz_dune_grid = np.zeros([20, 11])  # dune domain is 11 cells (m) wide
    new_dune_domain, rebuild_dune_volume = rebuild_dunes(
        yxz_dune_grid, max_dune_height=2.4, min_dune_height=1.4, dz=1, rng=False
    )
    assert_array_almost_equal(
        new_dune_domain, np.array([np.arange(2.4, 1.3, -0.1)] * 20)
    )


@pytest.mark.parametrize("dz", [0.5, 1.0, 2.0])
@pytest.mark.parametrize("min_height,max_height", [(1.0, 3.0), (3.0, 1.0), (2.0, 2.0)])
def test_rebuild_dunes_interpolation_with_dz(dz, min_height, max_height):
    """Check values for dz and min and max dune heights."""
    dune_height = np.ones((4, 3))

    expected = np.full_like(dune_height, 1.0 / dz)
    expected[:] *= [max_height, 0.5 * (max_height + min_height), min_height]

    new_dune_height, volume_change = rebuild_dunes(
        dune_height,
        max_dune_height=max_height,
        min_dune_height=min_height,
        dz=dz,
        rng=False,
    )
    assert_array_almost_equal(new_dune_height, expected)
    assert volume_change == pytest.approx(new_dune_height.sum() - dune_height.sum())


@pytest.mark.parametrize("ny", [1, 2, 3, 1000])
@pytest.mark.parametrize("nx", [2, 3, 1000])
def test_rebuild_dunes_interpolation_sizes(ny, nx):
    """Check using various array sizes for the inital dune height."""
    dune_height = np.ones((ny, nx))

    new_dune_height, volume_change = rebuild_dunes(
        dune_height,
        max_dune_height=1.0,
        min_dune_height=-1.0,
        dz=1.0,
        rng=False,
    )

    assert new_dune_height.shape == (ny, nx)
    assert new_dune_height[:, 0] == pytest.approx(1.0)
    assert new_dune_height[:, -1] == pytest.approx(-1.0)


@pytest.mark.parametrize("fill", [-1.0, 0.0, 10.0])
@pytest.mark.parametrize(
    "rng", [True, False, np.random, np.random.default_rng(seed=1945)]
)
def test_rebuild_dunes_interpolation_volume_change(fill, rng):
    """Check the change in volume with different initial heights and rngs."""
    dune_height = np.full((4, 3), fill)

    new_dune_height, volume_change = rebuild_dunes(
        dune_height,
        max_dune_height=1.0,
        min_dune_height=-1.0,
        dz=1.0,
        rng=True,
    )

    assert volume_change == pytest.approx(new_dune_height.sum() - dune_height.sum())


def test_rebuild_dunes_interpolation_rng():
    """Check that the random number generators give different values."""
    rngs = [False, True, np.random, np.random.default_rng(seed=42)]

    volumes = []
    for rng in (False, True, np.random, np.random.default_rng(seed=42)):
        _, volume = rebuild_dunes(np.zeros((4, 3)), rng=rng)
        volumes.append(volume)

    assert len(np.unique(volumes)) == len(rngs)
    assert np.all(np.diff(np.unique(volumes)) > 1e-9)


def test_growth_params():
    # growth parameter should only change when yxz_dune_grid is greater than Dmax
    yxz_dune_grid = np.zeros([20, 11]) + 2
    Dmax = 3
    growthparam = np.zeros([1, 20]) + 0.7
    rmin = 0.6
    rmax = 0.8
    new_growth_parameters = set_growth_parameters(
        yxz_dune_grid,
        Dmax,
        growthparam,
        original_growth_param=None,
        rmin=rmin,
        rmax=rmax,
    )
    assert_array_almost_equal(growthparam, new_growth_parameters)

    # growth parameters should all go to zero
    Dmax = 1
    new_growth_parameters = set_growth_parameters(
        yxz_dune_grid,
        Dmax,
        growthparam,
        original_growth_param=None,
        rmin=rmin,
        rmax=rmax,
    )
    assert np.all(new_growth_parameters) == 0

    # only last grid cell has dune growth parameter go to zero (dune height above
    # dune max)
    yxz_dune_grid = np.zeros([4, 2]) + 2
    yxz_dune_grid[3, :] = 4
    Dmax = 3
    growthparam = np.zeros([1, 4]) + 0.7
    new_growth_parameters = set_growth_parameters(
        yxz_dune_grid,
        Dmax,
        growthparam,
        original_growth_param=None,
        rmin=rmin,
        rmax=rmax,
    )
    assert all([a == b] for a, b in zip(new_growth_parameters, [0.7, 0.7, 0.7, 0.0]))

    # check the scenario where at the previous time step growth rate was zero but now
    # we want to change it back to 0.7 because the dune height dropped below Dmax
    yxz_dune_grid = np.zeros([4, 2]) + 2
    Dmax = 3
    original_growth_param = np.zeros([1, 4]) + 0.6
    growthparam = np.zeros([1, 4]) + 0.7
    growthparam[0, 1:3] = 0
    new_growth_parameters = set_growth_parameters(
        yxz_dune_grid,
        Dmax,
        growthparam,
        original_growth_param=original_growth_param,
        rmin=None,
        rmax=None,
    )
    assert all([a == b] for a, b in zip(new_growth_parameters, [0.7, 0.7, 0.6, 0.6]))


def test_shoreface_nourishment():
    nourishment_volume = [0, 100, 300]
    new_beach_width = np.zeros(3)
    x_t = 0  # m
    x_s = 500  # m
    average_barrier_height = 2  # m
    shoreface_depth = 10  # m
    beach_width = 0  # m

    for i in range(3):
        [new_x_s, s_sf, new_beach_width[i]] = shoreface_nourishment(
            x_s,
            x_t,
            nourishment_volume[i],
            average_barrier_height,
            shoreface_depth,
            beach_width,
        )

    assert all([a == b] for a, b in zip(np.floor(new_beach_width), [0, 14, 42]))


def test_overwash_filter():
    """
    check overwash volumes removed (includes negative values, which can happen)
    """

    # CASE 1: uniform positive overwash
    barrier_overwash_removed = np.zeros(3)
    new_dunes = []
    expected_dunes = []

    post_xyz_interior_grid = (
        np.zeros([100, 20]) + 3.0
    )  # units of meters in X (cross-shore) Y (alongshore) Z (vertical)
    pre_xyz_interior_grid = post_xyz_interior_grid - 1.0
    yxz_dune_grid = np.zeros([20, 10])  # dune domain is 10 cells (m) wide
    # remove 40% of 1 m^3 of overwash in each cell,
    (
        new_yxz_dune_domain,  # [m], should be zero
        new_xyz_interior_domain,  # [m], should be 2.6 m depth in each cell
        barrier_overwash_removed[0],  # [m^3], should be 0.4 m^3 * 100 * 20 (800 m^3)
        new_ave_interior_height,  # [m] for the rest
        beach_width_new,
        x_s_new,
        s_sf_new,
    ) = filter_overwash(
        overwash_filter=40,  # remove 40% of overwash deposit
        # leave the rest of the overwash deposit, don't bulldoze to dunes
        overwash_to_dune=0,
        post_storm_xyz_interior_grid=post_xyz_interior_grid,
        pre_storm_xyz_interior_grid=pre_xyz_interior_grid,
        post_storm_yxz_dune_grid=yxz_dune_grid,
        # maximum height of artificial dunes in meters
        artificial_maximum_dune_height=5,
        sea_level=0,  # the rest of the variables are in meters
        barrier_length=20,
        x_s=200,
        x_t=5,
        beach_width=20,
        shoreface_depth=8,
        dune_spread_equal=False,
    )
    new_dunes.append(new_yxz_dune_domain)
    expected_dunes.append(np.zeros([20, 10]))

    # CASE 2: overwash only deposited in some areas
    post_xyz_interior_grid = (
        np.zeros([100, 20]) + 3.0
    )  # units of meters in X (cross-shore) Y (alongshore) Z (vertical)
    pre_xyz_interior_grid = post_xyz_interior_grid - 1.0
    post_xyz_interior_grid[0, :] = (
        2.0  # now make it so overwash wasn't deposited in some areas
    )
    yxz_dune_grid = np.zeros([20, 10])  # dune domain is 10 cells (m) wide
    # remove 40% of 1 m^3 of overwash in each cell,
    (
        new_yxz_dune_domain,  # [m], should be zero
        # [m], should be 2.6 m depth in each cell except for row 0, which should
        # be 2.0 m
        new_xyz_interior_domain,
        barrier_overwash_removed[1],  # [m^3], should be 0.4 m^3 * 99 * 20 (792 m^3)
        new_ave_interior_height,  # [m] for the rest
        beach_width_new,
        x_s_new,
        s_sf_new,
    ) = filter_overwash(
        overwash_filter=40,  # remove 40% of overwash deposit
        overwash_to_dune=0,
        post_storm_xyz_interior_grid=post_xyz_interior_grid,
        pre_storm_xyz_interior_grid=pre_xyz_interior_grid,
        post_storm_yxz_dune_grid=yxz_dune_grid,
        artificial_maximum_dune_height=5,  # max height of artificial dunes in meters
        sea_level=0,  # the rest of the variables are in meters
        barrier_length=20,
        x_s=200,
        x_t=5,
        beach_width=20,
        shoreface_depth=8,
        dune_spread_equal=False,
    )
    new_dunes.append(new_yxz_dune_domain)
    expected_dunes.append(np.zeros([20, 10]))

    # CASE 3: first row is eroded (channelized) due to overwash, the rest of the
    # grid sees deposition
    post_xyz_interior_grid = (
        np.zeros([100, 20]) + 3.0
    )  # units of meters in X (cross-shore) Y (alongshore) Z (vertical)
    pre_xyz_interior_grid = post_xyz_interior_grid - 1.0
    post_xyz_interior_grid[0, :] = 1.0
    yxz_dune_grid = np.zeros([20, 10])  # dune domain is 10 cells (m) wide
    # remove 50% total of 1 m^3 of overwash in each cell with deposition, and add
    # 50% of 1 m^3 for the row eroded
    # total overwash removed = (0.5 m^3 * 20 cells/row * 99 rows)
    #   - (0.5 m^3 * 20 cells/row * 1 row) = 980 m^3
    # to dune, only 1/5 of that volume == 196 m^3 / (10 * 20) added to each
    # cell == 0.98 m
    (
        new_yxz_dune_domain,
        new_xyz_interior_domain,
        barrier_overwash_removed[2],
        new_ave_interior_height,  # [m] for the rest
        beach_width_new,
        x_s_new,
        s_sf_new,
    ) = filter_overwash(
        overwash_filter=40,  # remove 40% of overwash deposit
        overwash_to_dune=10,
        post_storm_xyz_interior_grid=post_xyz_interior_grid,
        pre_storm_xyz_interior_grid=pre_xyz_interior_grid,
        post_storm_yxz_dune_grid=yxz_dune_grid,
        artificial_maximum_dune_height=5,  # max height of artificial dunes in meters
        sea_level=0,  # the rest of the variables are in meters
        barrier_length=20,
        x_s=200,
        x_t=5,
        beach_width=20,
        shoreface_depth=8,
        dune_spread_equal=False,
    )
    new_dunes.append(new_yxz_dune_domain)
    expected_dunes.append(np.zeros([20, 10]) + 0.98)  # m

    assert (np.round(barrier_overwash_removed) == [800, 792, 980]).all()
    assert all([a == b] for a, b in zip(new_dunes, expected_dunes))
    # assert_array_almost_equal(barrier_overwash_removed, [800, 792, 990])


def test_shoreline_migration(tmp_path, datadir, monkeypatch):
    """
    As a check on the dynamics in Barrier3D, here we want to see if the dunes
    migrate when the beach width goes to zero and the shoreline surpasses a full
    cell width (10 m). Indeed, dunes only migrate when humans allow them to
    (beach width = 0), and when the shoreline moves a full cell width -- in year
    58 and 65. Note that if one was to check the `post_storm_x_s`, they would find
    that the dunes actually migrated at 57.5 since dune migration occurs prior
    to any human modifications.
    """
    monkeypatch.chdir(tmp_path)
    CASCADE_NOURISHMENT_OUTPUT = run_cascade_nourishment_dynamics(datadir)

    iB3D = 0

    frac_grid_cell = np.array(CASCADE_NOURISHMENT_OUTPUT.barrier3d[iB3D]._x_s_TS) % 1
    diff = np.hstack([0, np.diff(frac_grid_cell)])
    diff[
        ~np.array(CASCADE_NOURISHMENT_OUTPUT.nourishments[iB3D]._dune_migration_on)
    ] = 0
    shoreline_transgressed = diff < 0
    dunes_migrated = CASCADE_NOURISHMENT_OUTPUT.barrier3d[iB3D]._ShorelineChangeTS < 0

    assert np.all(shoreline_transgressed == dunes_migrated)


def test_shoreline_road_relocation(tmp_path, datadir, monkeypatch):
    """
    Does the roadway relocate when the shoreline eats up the dune?
    """
    monkeypatch.chdir(tmp_path)
    CASCADE_ROADWAY_OUTPUT = run_cascade_roadway_dynamics(datadir)

    iB3D = 0

    dunes_migrated = CASCADE_ROADWAY_OUTPUT.barrier3d[iB3D]._ShorelineChangeTS < 0
    road_relocated = CASCADE_ROADWAY_OUTPUT.roadways[iB3D]._road_relocated_TS > 0
    roadway = CASCADE_ROADWAY_OUTPUT.roadways[iB3D]
    road_setback_TS = roadway._road_setback_TS

    diff_road_setback = np.hstack([0, np.diff(road_setback_TS)])
    road_relocated_based_on_setback = diff_road_setback > 0

    assert np.all(road_relocated_based_on_setback == road_relocated)
    assert np.all(dunes_migrated[road_relocated])
    assert np.array_equal(roadway.triggered_relocation_TS, road_relocated)
    assert not roadway.relocation_incomplete_TS.any()
    assert not roadway.historical_relocation_requested_TS.any()
    assert not roadway.forced_relocation_TS.any()
