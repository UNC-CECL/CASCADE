# CASCADE model variables

Every input CASCADE takes, its default, and the value the Hatteras hindcast uses.

- **Default**: the upstream value (constructor default, BRIE coupler constant, or
  the CASCADE template `data/default_cascade_variables/barrier3d-default-parameters.yaml`).
- **Hatteras**: what `scripts/real-world-cases/Hatteras/hatteras_ms/HAT_hindcast.py` passes through
  `build_cascade()` (`scripts/cascade_pipeline/hindcast.py`), with wave and run
  settings from `hat_run.yaml` / `HAT_*` variables, and Barrier3D settings from
  `data/hatteras_init/Hatteras-CASCADE-parameters.yaml`.
- **Units**: as you enter them. Barrier3D works internally in decametres relative
  to MHW and converts the scalar parameters itself (`/10`, and `/10 - MHW` for
  elevations); the `.npy` elevation and dune grids must already be in dam. Full
  datum and conversion record: `UNITS.md`.
- **Changed**: `yes` = differs from default; `no` = same; `period` = depends on the
  calibration/test period; `n/a` = has no effect in the Hatteras setup.

Compiled 2026-10-13 from the code, not from a run's saved output. Updated 2026-12-10: beta, dune growth, C1/C2 (option C), DShoreface, HdDiffu; 2026-12-15: C1/C2 (climb-rule refit).

## 1. `Cascade(...)` constructor (`cascade/cascade.py`)

| Variable | Group | Default | Hatteras | Changed | Units | Meaning |
|---|---|---|---|---|---|---|
| `datadir` | Files | — | `data/hatteras_init` | yes | — | Folder the inputs resolve against |
| `name` | Files | "default" | run name | yes | — | Run name |
| `elevation_file` | Files | barrier3d-default-elevation.npy | one per domain (topo version resolved) | yes | — | Initial interior topography |
| `dune_file` | Files | barrier3d-default-dunes.npy | one per domain | yes | — | Initial dune heights |
| `parameter_file` | Files | barrier3d-default-parameters.yaml | Hatteras-CASCADE-parameters.yaml (copied per run) | yes | — | Barrier3D parameter file |
| `storm_file` | Files | cascade-default-storms.npy | 1997–2009 or 2010–2025 series | period | — | Storm series |
| `num_cores` | Run | 1 | 1 | no | — | Parallel cores |
| `alongshore_section_count` | Run | 6 | 120 (90 real + 15 buffer each side) | yes | — | Number of 500 m domains |
| `time_step_count` | Run | 200 | run years + 1 (14 for 1996, 17 for 2009) | period | yr | Number of states |
| `alongshore_transport_module` | Modules | True | True | no | — | BRIE alongshore transport |
| `beach_nourishment_module` | Modules | True | per-domain list (community and nourished domains) | yes | — | Nourishment and dune management |
| `roadway_management_module` | Modules | False | per-domain list along NC-12 | yes | — | Road management |
| `community_economics_module` | Modules | False | False | no | — | CHOM |
| `sandbag_management_on` | Modules | False | False | no | — | Sandbag height floor |
| `enable_shoreline_offset` | Modules | False | True | yes | — | Apply a starting shoreline offset |
| `shoreline_offset` | Modules | [] | measured offset per domain | yes | m | Cross-shore start position |
| `wave_height` | Waves | 1 | 3.0 since 2026-10-29 (was 2.0): best shoreline fit of Hs 2.0/2.5/3.0 | yes | m | Deepwater Hs |
| `wave_period` | Waves | 7 | 7.5 | yes | s | Peak period |
| `wave_asymmetry` | Waves | 0.8 | 0.60 (option B) since 2026-12-17; 0.55 2026-12-15 to 12-17, 0.6 before | yes | — | Fraction of waves from the left, looking onshore |
| `wave_angle_high_fraction` | Waves | 0.2 | 0.49 since 2026-12-15 (was 0.5) | yes | — | Fraction of waves at more than 45° |
| `bay_depth` | Environment | 3.0 | 3.0 | no | m | Back-barrier bay depth |
| `s_background` | Environment | 0.001 | 0.001 | no | — | Background slope |
| `berm_elevation` | Environment | 1.9 | 1.7 | yes | m NAVD88 | Berm elevation |
| `MHW` | Environment | 0.46 | 0.36 | yes | m NAVD88 | Mean high water (Duck gauge) |
| `beta` | Environment | 0.04 | 0.06 since 2026-10-20: the storm series' run-up slope | yes | — | Beach slope for run-up |
| `sea_level_rise_rate` | Environment | 0.004 | 0.002 (1996) / 0.006 (2009) | period | m/yr | RSLR |
| `sea_level_rise_constant` | Environment | True | True | no | — | Linear RSLR |
| `background_erosion` | Environment | 0.0 | per-domain list from the source/sink preset (all 0 under zeroBE) | yes | m/yr | Imposed shoreline change |
| `min_dune_growth_rate` | Dunes | 0.25 | 0.03 for 1996-2009 (refitted 2026-12-10 on the C base), 0.02 for 2009-2025; was 0.55 | yes | — | Minimum dune growth rate |
| `max_dune_growth_rate` | Dunes | 0.65 | 0.05 for 1996-2009 (2026-12-10), 0.04 for 2009-2025; was 0.95 | yes | — | Maximum dune growth rate |
| `road_ele` | Road | 1.7 | measured per domain | yes | m MHW | Road elevation |
| `road_width` | Road | 30 | 20 | yes | m | Road width |
| `road_setback` | Road | 30 | measured per domain (setback file) | yes | m | Road setback from the dune line |
| `road_relocation_setback` | Road | None | 20 | yes | m | Setback of a relocated road |
| `dune_design_elevation` | Road | 3.7 | 3.94 (= 4.3 m NAVD88, Velasquez-Montoya et al. 2021; 3.0 until 2026-10-13) | yes | m MHW | Dune rebuild target |
| `dune_minimum_elevation` | Road | 2.2 | 0.0 (raised to berm + 0.3) | yes | m MHW | Dune rebuild trigger |
| `trigger_dune_knockdown` | Road | False | False | no | — | Reset dunes after the road is abandoned |
| `group_roadway_abandonment` | Road | None | None | no | — | Abandon roads in groups |
| `nourishment_interval` | Nourishment | None | None (fills injected by year from the schedule) | no | yr | Years between fills |
| `nourishment_volume` | Nourishment | 300 | 0 at start; historical volumes injected per year | yes | m³/m | Fill volume |
| `overwash_filter` | Nourishment | 40 | 40 in community zones, 90 at Rodanthe GIS 77-83 (since 2026-11-04), 0 elsewhere | yes | % | Overwash removed from the interior |
| `overwash_to_dune` | Nourishment | 10 | 9 | yes | % | Overwash moved to the dunes |
| `beach_full_cross_shore` | Nourishment | 70 | 70 | no | m | Target beach width |
| `sandbag_elevation` | Nourishment | 1.5 | 0 | n/a | m above the berm | Dune height sandbags restore (sandbags off) |
| `number_of_communities` | CHOM | 1 | 1 | n/a | — | CHOM communities |
| `sand_cost` | CHOM | 10 | 10 | n/a | $/m³ | Unit cost of sand |
| `taxratio_oceanfront` | CHOM | 1 | 1 | n/a | — | Oceanfront share of the tax burden |
| `external_housing_market_value_oceanfront` | CHOM | 6e5 | 6e5 | n/a | $ | Comparable house outside the system |
| `external_housing_market_value_nonoceanfront` | CHOM | 4e5 | 4e5 | n/a | $ | Same, non-oceanfront |
| `fixed_cost_beach_nourishment` | CHOM | 2e6 | 2e6 | n/a | $ | Fixed cost per fill |
| `fixed_cost_dune_nourishment` | CHOM | 2e5 | 2e5 | n/a | $ | Fixed cost per dune build |
| `nourishment_cost_subsidy` | CHOM | 10e6 | 10e6 | n/a | $ | Subsidy on the nourishment plan |
| `house_footprint_x` | CHOM | 15 | 15 | n/a | m | House footprint, cross-shore |
| `house_footprint_y` | CHOM | 20 | 20 | n/a | m | House footprint, alongshore |

## 2. Fixed inside the BRIE coupler (`cascade/brie_coupler.py`)

| Variable | Default | Hatteras | Changed | Units | Meaning |
|---|---|---|---|---|---|
| `ast_model` | True | True | no | — | BRIE alongshore transport on |
| `barrier_model` | False | False | no | — | BRIE's own overwash off |
| `inlet_model` | False | False | no | — | Inlets off |
| `b3d` | True | True | no | — | Barrier3D overwash on |
| `z` | 10.0 | 10.0 | no | m | Initial sea-level reference |
| `Jmin` | 10000 | 10000 | no | m | Minimum inlet spacing |
| `a0` | 0.5 | 0.5 | no | m | Tide amplitude |
| `marsh_cover` | 0.5 | 0.5 | no | — | Back-barrier marsh fraction |
| `dy` | 500 | 500 | no | m | Domain length |
| `dt` | 1 | 1 | no | yr | Time step |
| `dtsave` | 1 | 1 | no | yr | Save spacing |
| `h_b_crit` | 1.44 (= 1.9 − 0.46) | 1.34 (= 1.7 − 0.36) | yes | m above MHW | Critical barrier height = berm − MHW; sets shoreline diffusivity |

## 3. Barrier3D parameters

"Set by CASCADE" = written into the parameter file at start-up
(`brie_coupler.py:117-185`), so editing the file has no effect. Keys missing from
the Hatteras file take Barrier3D's built-in default
(`Barrier3D/barrier3d/configuration.py`), which is not always the CASCADE
template's value.

| Variable | Group | Default (CASCADE template) | Hatteras | Changed | Set by CASCADE | Meaning |
|---|---|---|---|---|---|---|
| `BarrierLength` | Geometry | 500 | 500 | no | ✓ | Domain length [m] |
| `BayDepth` | Geometry | 3.0 | 3.0 | no | ✓ | Bay depth [m] |
| `DShoreface` | Shoreface | 8.9 | 26.7 (= 8.9 × Hs 3.0; the file's 22.25 is from Hs 2.5 and is overwritten) | yes | ✓ | Shoreface depth [m] |
| `LShoreface` | Shoreface | 524.4 | computed by BRIE | yes | ✓ | Shoreface length [m] |
| `ShorefaceToe` | Shoreface | 1100 | computed by BRIE | yes | ✓ | Shoreface toe position [m] |
| `s_sf_eq` | Shoreface | 0.0170 | computed by BRIE | yes | ✓ | Equilibrium shoreface slope [–] |
| `k_sf` | Shoreface | 19325 | computed by BRIE | yes | ✓ | Shoreface flux constant [m³/m/yr] |
| `MHW` | Water level | 0.46 | 0.36 | yes | ✓ | Mean high water [m NAVD88] |
| `TideAmp` | Water level | 1.2 | — | n/a | | Not read by Barrier3D |
| `RSLR_Constant` | Water level | true | true | no | ✓ | Linear RSLR |
| `RSLR_const` | Water level | 0.004 | 0.002 / 0.006 | period | ✓ | RSLR [m/yr] |
| `beta` | Storms | 0.04 | 0.06 since 2026-10-20 (from `BEACH_SLOPE` in the run setup) | yes | ✓ | Beach slope for run-up |
| `storm_file` | Storms | default series | period storm series | period | ✓ | Storm series file |
| `StormSeries` | Storms | [] | [] | no | | Storm series held in memory |
| `StormStart` | Storms | 2 | 1 since 2026-10-28: storms run from the first model year (1997 for the 1996 start); before, unset, Barrier3D's 2 skipped the first year's storms | no | ✓ | Model year storms start |
| `BermEl` | Dunes | 1.9 | 1.7 | yes | ✓ | Berm elevation [m NAVD88] |
| `Dmaxel` | Dunes | 3.4 | 12.2 since 2026-10-20: Dmax 10.5 m above the berm (1.7), near the tallest 1996 crest (12.1); one value island-wide, both periods; chosen with growth 0.01-0.03 on the earlier dune start (was 5.5, 10-13 to 10-20) | yes | | Maximum dune elevation [m NAVD88]; the height every dune grows toward |
| `DuneCeilingFromStart` | Dunes | not in base Barrier3D (local fork only; built-in false) | removed 2026-10-13 (was true 09-28 to 10-13) | no | | Per-cell ceiling = starting crest; dropped to stay on the base model |
| `DuneCeilingFloor` | Dunes | not in base Barrier3D (local fork only; built-in 0.5) | removed 2026-10-13 | no | | Lowest per-cell ceiling, above the berm [m]; unused without per-cell ceilings |
| `Dstart` | Dunes | 0.5 | 0.5 (built-in) | no | | Initial dune height above the berm [m] |
| `DuneWidth` | Dunes | 20 | 20 (built-in) | no | | Dune width [m] |
| `DuneRestart` | Dunes | 0.075 | 0.075 (built-in) | no | | Restart height of a destroyed dune [m] |
| `DuneParamStart` | Dunes | true | true | no | ✓ | Read dune heights from file |
| `DuneParamMultipleRows` | Dunes | not in template (built-in false) | false (built-in) | no | | Multi-row dune file |
| `GrowthParamStart` | Dunes | false | false | no | ✓ | Read growth rates from file |
| `growth_param_file` | Dunes | barrier3d-default-growthparam.npy | built-in name | n/a | | Growth-rate file (unused) |
| `rmin` | Dunes | 0.25 | 1996-2009: 0.03 since 2026-12-10, refitted on the C dune-lowering base to the stable-dune lidar (experiments/2026-12-10-growth-on-C). 2009-2025: 0.02, from the 2014-2019 lidar (2026-10-21); 1996-2009 raised from 0.01 (stable dunes, 2026-10-20) on 2026-10-29 to go with dune collision; was 0.55; one rate island-wide (Cape Point's own 0.10-0.20 dropped 2026-10-21) | yes | ✓ | Minimum dune growth rate |
| `rmax` | Dunes | 0.65 | 1996-2009: 0.05 since 2026-12-10 (0.04 from 2026-10-29, 0.03 before); 2009-2025: 0.04; was 0.95 | yes | ✓ | Maximum dune growth rate |
| `C1` | Dunes | 8.8 | 25.1 since 2026-12-11 (option C refitted with the lidar climb-rule crests; tested on 1996-2009 and 2009-2025; was 23.1 from 12-10, 0.5 from 12-09) | yes | | Empirical dune erosion parameter [m] |
| `C2` | Dunes | 4.6 | 3.97 since 2026-12-11 (with C1: ~5% at Rnorm 1.1 rising to 9.5% at 2; was 1.25 from 12-10, -11.3 from 12-09) | yes | | Empirical dune erosion parameter [m] |
| `HdDiffu` | Dunes | 0.75 | 0.75 (built-in; matches the lidar crest roughness, checked 2026-12-09) | no | | Largest height step between neighbouring dune cells [m] |
| `dune_file` | Files | domain_1_resampled_dune.npy | per domain | yes | ✓ | Dune file |
| `elevation_file` | Files | domain_1_resampled_topography.npy | per domain | yes | ✓ | Topography file |
| `Rat` | Shoreline | -1.0 | per-domain background erosion | yes | ✓ | Background erosion rate [m/yr] |
| `Cx` | Overwash | 10 | 10 (built-in) | no | | Slope multiplier in flow routing |
| `nn` | Overwash | 0.5 | 0.5 (built-in) | no | | Flow-routing exponent |
| `mm` | Overwash | 2.0 | 2.0 (built-in) | no | | Sediment-transport exponent |
| `MaxUpSlope` | Overwash | 0.25 | 0.25 (built-in) | no | | Steepest upslope flow can climb [m/m] |
| `threshold_in` | Overwash | 0.25 | 0.25 (built-in) | no | | Inundation vs run-up threshold [m³/hr] |
| `Ki` | Overwash | 7.5e-6 | 7.5e-6 (built-in) | no | | Transport coefficient, inundation |
| `Kr` | Overwash | 7.5e-5 | 7.5e-5 (built-in) | no | | Transport coefficient, run-up |
| `Rin_i` | Overwash | 0.1 | **0.25** (built-in) | yes | | Infiltration, inundation |
| `Rin_r` | Overwash | 2.0 | 2.0 (built-in) | no | | Infiltration, run-up |
| `OWss_i` | Overwash | 2 | 2 (built-in) | no | | Overwash substeps, inundation |
| `OWss_r` | Overwash | 1 | 1 (built-in) | no | | Overwash substeps, run-up |
| `Qs_min` | Overwash | 1.0 | 1.0 (built-in) | no | | Minimum discharge for transport [m³/hr] |
| `Qs_bb_min` | Overwash | 1 | 1.0 (built-in) | no | | Minimum sediment flux into the bay [m³/hr] |
| `Cbb_i` | Overwash | 0.85 | **0.8** (built-in) | yes | | Bay sediment-load decay, inundation |
| `Cbb_r` | Overwash | 0.7 | **0.5** (built-in) | yes | | Bay sediment-load decay, run-up |
| `Shrub_ON` | Shrubs | 0 | 0 | no | ✓ | Shrubs off (forced) |
| `Dshrub` | Shrubs | 2.75 | 2.75 (built-in) | n/a | | Minimum fronting-dune elevation for shrubs [m] |
| `MaxShrubHeight` | Shrubs | 5.3 | 5.2 (built-in) | n/a | | Maximum shrub height [m] |
| `ShrubEl_min` / `ShrubEl_max` | Shrubs | 1.2 / 2.3 | 1.2 / 2.3 (built-in) | n/a | | Shrub elevation range [m NAVD88] |
| `Qshrub_max` | Shrubs | 0.15 | 0.15 (built-in) | n/a | | Largest overwash reduction by a shrub cell |
| `BurialLimit` / `UprootLimit` | Shrubs | 0.75 / -0.2 | 0.75 / -0.2 (built-in) | n/a | | Shrub burial limit (Barrier3D labels it m but describes a percentage of height) and erosion limit [m] |
| `SalineLimit` | Shrubs | 5 | 0.05 (built-in) | n/a | | Saline-flooding discharge limit for shrubs [m³/hr] |
| `SprayDist` | Shrubs | 170 | 170 (built-in) | n/a | | Salt-spray distance [m] |
| `TimeFruit` | Shrubs | 5 | 5 (built-in) | n/a | | Age shrubs start fruiting [yr] |
| `Seedmin` / `Seedmax` | Shrubs | 100 / 1000 | 1000 / 10000 (built-in) | n/a | | Seeds per shrub per year |
| `GermRate` / `Female` | Shrubs | 0.6 / 0.5 | 0.6 / 0.5 (built-in) | n/a | | Germination rate, female fraction |
| `disp_mu` / `disp_sigma` | Shrubs | -0.72 / 1.5 | -0.72 / 1.5 (built-in) | n/a | | Seed dispersal distribution |
| `TMAX` | Run | 19 (left over) | run years + 1 | period | ✓ | Run length |
| `SeededRNG` | Run | true | true (built-in) | no | | Fixed random seed |
| `enable_sandbags` | Sandbags | false | false | no | ✓ | Sandbag switch |
| `Sandbag_elevation` | Sandbags | 1.9 | 0 | n/a | ✓ | Sandbag dune height above the berm [m] |

## 4. Hatteras additions (not CASCADE inputs)

Run settings from `scripts/real-world-cases/Hatteras/hatteras_ms/hat_run.yaml`, overridable by `HAT_*` variables
(`HAT_hindcast_config.py`).

| Variable | Code default | Meaning |
|---|---|---|
| `start_year` | 1996 | Period key (DEM year) |
| `source_sink_preset` | zeroBE | Background erosion preset |
| `scenario` | full_management | Management scenario |
| `relocations` | None | Historical road relocations on/off |
| `geometry` | base | Reach (90 real domains) |
| `groin_enabled` | False | GroinManager on/off (`Cascade(groin_module=...)`) |
| `groin_strength_1996` | 0.20 (option B, since 2026-12-17; 0.80 before) | Share of the arriving drift the groin holds back, 1996 start |
| `groin_strength_2009` | 0.10 (option B, fitted on 2009-2016, since 2026-12-17; 0.80 before) | Share of the arriving drift the groin holds back, 2009 start |
| `groin_trap_weights` | 1/2, 1/3, 1/6 | Shares of the trapped sand put on GIS 6, 7, 8 |
| `groin_spread_weights` | 0, 1/2, 1/3, 1/6 | Shares of GIS 6's loss across the groin face taken from GIS 6, 7, 8, 9 |
| `groin_strength` | None | Overrides both when set; needed for any other start year (0.25 = whole-life strength) |
| `groin_end_year` | 2026 | First year the groin no longer works: on through 2025 since 2026-12-17 (2017, the Buxton fill, before) |
| `relocation_setback_m` | 20.0 | Relocated-road setback [m] |
| `sandbags` | False | Sandbag placement |
