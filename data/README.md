# Data

Hourly point forcing for snobal and the observations used to evaluate it.
Licensed CC-BY-4.0 (`LICENSE`). The forcing and depth records are archived,
with fuller processing notes and the timestamped CSV versions, at
https://doi.org/10.5281/zenodo.24948522 (Skiles 2026). Times are local standard time (MST, UTC-7)
unless a file says otherwise; there is no daylight saving anywhere.

## Atwater Study Plot, UT (40.5915 N, 111.6378 W, 2672 m)

### `atwater/`: station forcing, `.input` files

Four files per water year: `_snobal_Data.input` (`S_n I_lw T_a e_a u T_g`),
`_snobal_PrecipFile.input` (`t m_pp percent_snow rho_snow T_pp`),
`_inheight.properties.input` (heights: 5 m wind and temperature, z_0 0.003 m,
z_g 0.15 m) and `_snow.properties.input` (initial snow). No timestamps: the
first record is Oct 1 00:00 MST except where noted.

| WY | Notes |
|---|---|
| 2020 | Plot gauge. Starts 2019-12-20 13:00 (radiometer installed) with 1.295 m of snow; initial density 300 kg/m3 (estimate) |
| 2021 | Plot gauge. Starts 2020-10-01 01:00 (source logger clock shifted onto MST). Incoming longwave about 20-35 W/m2 lower than in other years (sensor or processing, unresolved) |
| 2022 | Alta Guard gauge (UDOT Snow Safety Program) x 1.40 for undercatch |
| 2023 | SNOTEL 1308, but the total (2741 mm Oct-Jun) matches neither SNOTEL 1308 (gauge nearly buried Feb-Jun) nor Alta Guard: **uncertain**. Met variables 1 h late Mar-Sep (daylight time in the source). Snow exceeds 5 m and buries the sensors, so run with `model: {min_height_above_snow: 0.5}` |
| 2024 | SNOTEL 1308. The original precipitation file was one day late; this file has `m_pp` moved 24 h earlier and phase and density rebuilt |
| 2025 | SNOTEL 1308. Met variables 1 h late Mar-Sep (daylight time in the source) |
| 2026 | SNOTEL 1308; record ends May 31. The AGU 2026 runs start Nov 1 with precipitation x 0.956 (see `examples/agu2026/run_agu2026.py`) |

Built recipe (WY2020-2021 rebuilt from the plot's raw logger files to match
WY2022-2026): `S_n` net solar (>= 0), `I_lw` incoming longwave, `e_a` from RH
over water, wind floored at 0.5 m/s, `T_g` constant -2.5 C. In the WY2022
and WY2024 precipitation files `T_pp` is the dew point in wet hours (vapor
pressure scaled to ice below 0 C, Magnus 17.67/243.5) and air temperature
otherwise, with phase and density from the lookup table in
`snobal_box/phase.py`; `precip: {rain_temperature: dewpoint_wet}` applies
the same rule to any year.

Credit: Atwater Study Plot is described in Skiles, Clark and Ragar (2022),
Hydrological Processes 36(3), https://doi.org/10.1002/hyp.14558.

### `atwater/observations/atwater_obs_hourly.csv`

| Column | Source |
|---|---|
| `time_MST` | hour, MST |
| `depth_m` | Plot SR50 snow depth, 2018-12 to 2026-11 (plot logger to June 2021, Synoptic ATH20 after). Cleaned: range check, 25 h median spike filter, sensor-reset and offset periods masked (WY2023 after May 23, WY2024 Oct 1-23 and Mar 27-30), masked after melt-out and Jul-Sep |
| `snotel_swe_mm`, `snotel_depth_m` | NRCS SNOTEL 1308 (Atwater), hourly, WY2023-WY2026, provisional NRCS data. Spike filter (25 h median, 40 mm / 0.25 m) plus a 5-day median filter for day-long SWE dropouts. The pillow sits in a drift-prone spot, so its SWE is an upper bound for the plot |

### `atwater_hrrr/{open,forested}/`: HRRR forcing

HRRR-derived hourly forcing from 100 m iSnobal runs, extracted at the plot,
WY2021-2024, times in UTC, snobal variables (preset `hrrr_extract`).
`cell_config.json` gives each cell's location and settings.

- `forested/` (`_nearest_`): the nearest cell, 43 m away, 2662 m, canopy
  transmissivity 0.44: about a third of the open net solar, 40-70 W/m2
  more longwave, wind about 0.8 m/s.
- `open/` (`_c-1_r0_`): 106 m away, 2671 m, no canopy. Used in the AGU 2026
  talk.

Precipitation, air temperature and vapor pressure are the same in both.

## Swamp Angel Study Plot, CO (37.9069 N, 107.7113 W, 3371 m)

Swamp Angel Study Plot data are collected, maintained and provided by the
Center for Snow and Avalanche Studies (CSAS), Silverton, Colorado
(https://snowstudies.org). Anyone using these files should acknowledge CSAS
and cite Landry, Buck, Raleigh and Clark (2014), Water Resources Research 50,
1773-1788, https://doi.org/10.1002/2013WR013711.

### `swamp_angel/insitu/`: station forcing, `.input` files, WY2006-WY2025

Built from CSAS hourly records (hour-ending MST). Each year runs Oct 1 00:00
to Jul 31 23:00 from bare ground. Heights 3.8 m wind and temperature, z_0
0.001 m, z_g 0.15 m.

| Variable | Choice |
|---|---|
| `T_a` | upper sensor, mean of hourly min and max (no hourly mean before 2024); lower sensor plus mean offset where upper is missing |
| `e_a` | upper RH (capped at 100%) times saturation over water |
| `u` | upper wind, floored at 0.5 m/s; lower wind times mean ratio where upper is missing (Feb-Jul 2007) |
| `S_n` | incoming minus reflected, using daily albedo from the downward pyranometer (10-15 h) clipped to 0.10-0.90; incoming raised to at least reflected/0.9 because the upward dome is often snow covered |
| `I_lw` | pyrgeometer |
| `T_g` | mean of measured 10 and 20 cm soil temperature |
| `m_pp` | hourly gauge total, **no undercatch correction** |
| phase, density | lookup table on air temperature (`T_pp = T_a`) |
| gaps | linear up to 6 h; longer gaps from the mean diurnal cycle of the surrounding +-7 days (largest: WY2013 October radiation, WY2022 late Oct-Nov all met) |

WY2004-05 are not included (no radiation before January 2005).

### `swamp_angel/observations/`

- `sasp_obs_hourly.csv`: CSAS sonic depth after QC (range check, 25 h median
  spike filter, negatives to 0; CSAS blanks depth once the plot is bare) and
  snow scale SWE (`swe_scale_mm`, WY2025 only). Times hour-ending MST.
- `sasp_snow_pits.csv`: 242 Swamp Angel snow pits, WY2007-WY2025 (no WY2006
  or WY2014 files), transcribed by eye from scanned CSAS pit forms: total
  depth `HS_cm`, bulk `SWE_mm`, and the source file and page. Times as
  written on the form (MST or MDT, see `note`).

### `swamp_angel/hrrr/{open,forested}/`: HRRR forcing

As for Atwater, WY2021-2024, UTC. `forested/` is the nearest cell (47 m,
3382 m, canopy transmissivity 0.2); `open/` (`_c2_r1_`) is 255 m away at
3359 m. HRRR air temperature lags the station by 7-8 h, so whether HRRR
stamps are hour-beginning or hour-ending is uncertain by one hour; the
examples treat them as UTC.
