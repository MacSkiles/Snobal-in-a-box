# snobal-box

[![tests](https://github.com/MacSkiles/snobal-in-a-box/actions/workflows/tests.yml/badge.svg)](https://github.com/MacSkiles/snobal-in-a-box/actions/workflows/tests.yml) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24948522.svg)](https://doi.org/10.5281/zenodo.24948522) [![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/MacSkiles/snobal-in-a-box/blob/main/notebooks/snobal_box_quickstart.ipynb)

snobal-box runs the snobal point snow energy and mass balance model
(Marks et al., 1999) from a single YAML configuration file, using either the
bundled example forcings or user-supplied hourly data. It is pure Python and
requires no compiled code or gridded setup.

```
pip install git+https://github.com/MacSkiles/snobal-in-a-box
snobal-box init my_site                 # template configuration and forcing CSV
snobal-box check my_site/my_site.yaml   # read and quality-check the forcing
snobal-box run   my_site/my_site.yaml   # run baseline and scenarios
```

From Python:

```python
import snobal_box as sb
res = sb.run_config('examples/atwater_wy25_insitu.yaml')
res.summary                 # one row per scenario
res.outputs['baseline']     # hourly model output
```

The notebook `notebooks/snobal_box_quickstart.ipynb` runs in Google Colab
and covers both the bundled example and user-uploaded forcing.

The bundled data and the `examples/agu2026/` experiments are the point runs
behind the AGU 2026 talk *Precipitation Phase and Density Parameterization: A
Source of Snow Mass Balance Bias in Headwater Basins* (Skiles, Hu and
Strong). See [AGU 2026 experiments](#agu-2026-experiments).

## Inputs

**Forcing** is hourly, in one of two formats:

| Format | Description | Start time |
|---|---|---|
| `csv` | A single file with a time column. Column names are mapped by a preset (`snobal`, `hrrr_extract`) or a `columns:` mapping. | Taken from the timestamps |
| `input` | The snobal `.input` file pair (data and precipitation files). | Set in the configuration: `start` or `water_year` |

Required variables are net solar radiation `S_n`, incoming longwave
radiation `I_lw`, air temperature `T_a`, vapor pressure `e_a`, wind speed `u`,
soil temperature `T_g` and precipitation mass `m_pp`. The variables
`percent_snow`, `rho_snow` and `T_pp` are optional; when absent they are
derived by the selected precipitation scheme.

**Site** parameters are elevation, measurement heights (`z_u`, `z_t`, `z_0`,
`z_g`) and initial snow conditions. They are given in the configuration, or
read from snobal `inheight` and `snow.properties` `.input` files.

## Start time

snobal `.input` files contain an hourly counter rather than timestamps, so the
start time must be specified:

- `water_year: 2025` sets the first record to 2024-10-01 00:00 in `timezone`.
- `start: '2024-10-01 00:00'` sets it explicitly.

Each run writes `config_resolved.yaml`, recording the start time used.

All times are timezone-aware. `timezone` is the zone of the input times and
`output_timezone` the zone of the output (for example, HRRR forcing in UTC
reported in MST as `Etc/GMT+7`).

## Precipitation phase and new snow density

snobal requires the snow fraction and new snow density of precipitation as
inputs. The `precip:` block selects how they are determined:

```yaml
precip:
  scale: 1.0
  phase: table              # auto | file | table | threshold | linear | dai2008
  phase_params: {}          # threshold: {T_threshold: 0}; linear: {T_snow: -1, T_rain: 3}
  phase_temperature: T_pp   # T_pp | T_a | dewpoint
  density: table            # auto | file | table | constant | hedstrom_pomeroy
  density_params: {}
  threshold_shift: 0.0      # degrees C; positive values increase the snow fraction
```

`file` uses the values in the forcing. `auto` (the default) uses `file` when
those columns are present and `table` otherwise. `table` is a temperature
lookup table consistent with the Atwater precipitation files: all snow below
-0.5 C, 75% at -0.5 to 0 C, 25% at 0 to 0.5 C and all rain above, with new
snow density stepping from 75 kg/m3 below -5 C to 250 kg/m3 near 0 C.
Additional schemes can be registered in `snobal_box/precip.py`.

`rain_temperature` sets the precipitation temperature `T_pp` from the
meteorology before the scheme is applied: `keep` (default, use the file),
`T_a`, `dewpoint`, or `dewpoint_wet`, which uses the dew point in hours with
precipitation and air temperature otherwise. `dewpoint_wet` is the rule the
Atwater precipitation files follow; with it the lookup table puts 95-97% of
Atwater WY2022 and WY2024 precipitation in the snow phase, against 71-80% on
air temperature.

## Scenarios

Each scenario applies changes to the baseline forcing:

```yaml
scenarios:
  # warming: air, humidity (RH held), longwave (sky emissivity held) and
  # precipitation temperature all shift; phase and density follow
  +2C:               {T_offset: 2.0, hold_rh: true, lw_with_T: true}
  # the same warming with precipitation phase, density and temperature held
  +2C energy only:   {T_offset: 2.0, hold_rh: true, lw_with_T: true, rebuild_phase: false}
  # only the precipitation warms: phase and density as under +2 C
  +2C phase only:    {precip_T_offset: 2.0}
  threshold -1C:     {threshold_shift: -1.0}       # lookup thresholds 1 C colder
  dai2008 phase:     {precip: {phase: dai2008, density: hedstrom_pomeroy}}
  undercatch:        {snowfall_scale: 1.15}        # snow part of precip only
  denser new snow:   {rho_snow_scale: 1.75, model: {melt_compaction: {max_density: 480, B: 1.0}}}
```

| Parameter | Effect |
|---|---|
| `T_offset` | C added to air and precipitation temperature |
| `hold_rh` | with `T_offset`, scale vapor pressure so relative humidity is unchanged |
| `lw_with_T` | with `T_offset`, scale incoming longwave by (T'/T)^4 |
| `precip_T_offset` | C added to precipitation temperature only |
| `rebuild_phase` | `false` keeps baseline precipitation under `T_offset` |
| `threshold_shift` | C added to the phase scheme's thresholds; positive gives more snow |
| `precip_scale`, `snowfall_scale` | multiply all precipitation, or the snow part only |
| `rho_snow_scale` | multiplies new snow density |
| `solar_scale`, `lw_offset`, `wind_scale`, `vapor_scale` | other meteorology |
| `precip` | any precipitation setting, e.g. `{phase: dai2008}` |
| `model` | any `model:` setting for this scenario only |

The `model:` block of a configuration holds `melt_compaction`
(`{max_density, B}`: densification by melt and rain, snobal's defaults are
550 kg/m3 and 0.4) and `min_height_above_snow` (a floor, in m, on the sensor
height above the snow surface, for snow deeper than the sensors are high).

## Outputs

Each run writes to `output/<name>/`:

- `summary.csv`, one row per scenario: peak SWE and date, half-melt date,
  melt-out date, depletion duration and rate, peak depth, snowfall, rain on
  snow, rain on bare ground, snow water input, sublimation, mass balance
  closure residual, snow fraction, number of neutral-stability substitutions,
  and peak depth relative to wind measurement height. When observations are
  supplied, bias, RMSE, correlation and timing errors for depth and SWE.
- `output_<scenario>.csv`, hourly model state and fluxes.
- `swe_depth.png`, `water.png` and `energy.png`.
- `config_resolved.yaml`, the full configuration used for the run.

`observations:` takes one CSV or a list of them; a block with a `name` (for
example `pits`) is reported with that prefix (`pits_swe_rmse`).

`snobal-box run --combined all.csv` combines the summaries of several
configurations.

## Data

All forcing is hourly. See `data/README.md` for sources and processing, and
[Zenodo](https://doi.org/10.5281/zenodo.24948522) for the archived dataset.

| Folder | Contents |
|---|---|
| `data/atwater/` | Atwater Study Plot, UT (2672 m), station forcing WY2020-WY2026, `.input` files |
| `data/atwater/observations/` | plot snow depth (SR50) 2018-2026 and SNOTEL 1308 SWE and depth WY2023-WY2026 |
| `data/atwater_hrrr/{open,forested}/` | HRRR forcing at the plot, WY2021-WY2024, two cells |
| `data/swamp_angel/insitu/` | Swamp Angel Study Plot, CO (3371 m), station forcing WY2006-WY2025, `.input` files |
| `data/swamp_angel/observations/` | sonic depth WY2004-WY2025, snow scale SWE WY2025, 242 snow pits WY2007-WY2025 |
| `data/swamp_angel/hrrr/{open,forested}/` | HRRR forcing at the plot, WY2021-WY2024, two cells |

The two HRRR cells differ only in canopy-adjusted radiation and wind;
precipitation, temperature and humidity are the same. The study plots are
clearings: their net solar matches the open cell, and their longwave and
wind sit between the two cells.

## Examples

The configurations in `examples/` run against the data in `data/`:

| Configuration | Forcing |
|---|---|
| `atwater_wy25_insitu.yaml` | Atwater station, WY2025, with +2 C split into energy and phase |
| `atwater_wy24_insitu.yaml` | Atwater station, WY2024, the same scenarios |
| `atwater_wy24_hrrr.yaml` | HRRR at Atwater (open cell), WY2024, four phase and density schemes |

WY2024 has both station and HRRR forcing, so the two WY2024 examples can be
compared directly.

## AGU 2026 experiments

`examples/agu2026/` holds the talk's point runs:

| File | What it shows |
|---|---|
| `atwater_wy25_compensating_errors.yaml` | depth right for the wrong reason |
| `sasp_wy25_insitu.yaml` | the same at Swamp Angel, against the snow scale and pits |
| `atwater_wy24_air_temperature.yaml` | -2 to +2 C, split into energy and phase |
| `warm_site_template.yaml` | a warm-winter site of your own |
| `run_agu2026.py` | every experiment at both sites, about 170 runs in 3 minutes on 4 cores |

```
python examples/agu2026/run_agu2026.py                    # all experiments
python examples/agu2026/run_agu2026.py air_temperature --extra my_site.yaml
```

Tables go to `output/agu2026/`. What they show:

- **Depth can look right for the wrong reason.** With measured forcing the
  model gets peak depth within a few percent but peak SWE low (Atwater
  WY2025: depth -3%, SWE -17% against SNOTEL 1308; Swamp Angel WY2025:
  -2% and -20% against the snow scale). The gauge under-catches snow and the
  lookup table's new snow density (about 90-110 kg/m3 in storms at Atwater,
  against about 175 kg/m3 from SNOTEL storm-day SWE and depth changes) is
  too low, so too little mass builds too much depth. Snowfall x1.15, new
  snow density x1.75 and melt densification capped at 480 kg/m3 (B = 1.0)
  bring peak SWE within 5% at Atwater WY2024-26 and 8% at Swamp Angel
  WY2025 with depth about unchanged. (WY2023 at Atwater is the exception;
  its precipitation input is uncertain.)
- **HRRR is low on SWE.** HRRR precipitation is 48-65% (Atwater) and
  80-86% (Swamp Angel) of the station gauge, and HRRR air temperature (open
  cell, Oct-Jun) is 1.2-1.7 C colder. Precipitation phase is a small term at
  these cold, high sites.
- **A 1-2 C shift matters most where precipitation falls near freezing.**
  +2 C cuts mean depth 7-27% at Atwater WY2021-25 and 41% in the warm
  WY2026 winter, where phase and density carry most of the loss (WY2026:
  -28% phase only, -14% energy only). At the WY2026 Utah warm sites shown in
  the talk (not distributed here) it was 27-49%.

## Provenance and license
## Provenance and license

Code is released under the MIT License (`LICENSE`). The physics core is
PySnobal 0.2.3 (CC0, a work of the US government); see `PROVENANCE.md`.
Data in `data/` are released under CC-BY-4.0 (`data/LICENSE`) and archived
on Zenodo. If you use them, please cite:

> Skiles, S. M. (2026). Hourly point forcing and snow observations for Snobal
> at Atwater Study Plot (Utah) and Swamp Angel Study Plot (Colorado)
> (Version 1.0) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.24948522

Swamp Angel data come from the Center for Snow and Avalanche Studies
(acknowledge CSAS and cite Landry et al. 2014,
https://doi.org/10.1002/2013WR013711). Atwater Study Plot is described in
Skiles et al. (2022), https://doi.org/10.1002/hyp.14558.

Sites: Atwater Study Plot (UT) and Swamp Angel Study Plot (CO). Senator Beck
Study Plot (CO) will follow.

## Reference

Marks, D., Domingo, J., Susong, D., Link, T., and Garen, D. (1999). A
spatially distributed energy balance snowmelt model for application in
mountain basins. Hydrological Processes, 13, 1935–1959.
