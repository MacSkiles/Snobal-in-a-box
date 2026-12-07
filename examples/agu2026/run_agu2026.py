"""Rerun the point-model experiments behind the AGU 2026 talk.

    python examples/agu2026/run_agu2026.py                  # everything
    python examples/agu2026/run_agu2026.py air_temperature  # one experiment
    python examples/agu2026/run_agu2026.py air_temperature --extra my_site.yaml

Experiments (tables are written to output/agu2026/):

  full_record        baseline skill against observations: Atwater WY2020-26
                     (plot depth, SNOTEL 1308 SWE) and Swamp Angel WY2006-25
                     (sonic depth, snow pits, WY2025 snow scale)
  compensating       baseline vs gauge undercatch + denser new snow + less
                     melt densification (Atwater WY2023-26, Swamp Angel WY2025)
  air_temperature    -2..+2 C, split into energy-only and phase-only parts
                     (Atwater WY2021-26)
  threshold_density  rain/snow threshold +-0.5, +-1 C and new snow density
                     x0.6-1.5 (Atwater WY2021-26)
  hrrr               station vs HRRR open and forested cells, WY2021-24, both
                     sites

`--extra` adds configs of your own (for example the WY2026 Utah warm sites,
see warm_site_template.yaml) to the air temperature and threshold/density
experiments. Their baseline settings are taken as they are; the experiment's
scenarios replace any scenarios in the file.

About 170 runs of a few seconds each; uses every core.
"""

import argparse
import copy
import os
import sys
from multiprocessing import Pool

import pandas as pd

import snobal_box as sb
from snobal_box.config import load_config

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..'))
DATA = os.path.join(ROOT, 'data')
OUT = os.path.join(ROOT, 'output', 'agu2026')

# --------------------------------------------------------------- site setup

ATW_OBS = {'file': f'{DATA}/atwater/observations/atwater_obs_hourly.csv',
           'time_column': 'time_MST', 'depth_column': 'depth_m',
           'swe_column': 'snotel_swe_mm'}
SASP_OBS = [{'file': f'{DATA}/swamp_angel/observations/sasp_obs_hourly.csv',
             'time_column': 'time_hour_ending_MST',
             'depth_column': 'depth_obs_m', 'swe_column': 'swe_scale_mm'},
            {'name': 'pits',
             'file': f'{DATA}/swamp_angel/observations/sasp_snow_pits.csv',
             'time_column': 'time', 'depth_column': 'HS_cm',
             'depth_units': 'cm', 'swe_column': 'SWE_mm'}]

# Atwater WY2020 starts when the radiometer went in, with snow on the ground;
# WY2021 is on the Synoptic clock one hour after midnight; WY2026 starts
# Nov 1 with the gauge x0.956, as in the talk's WY2026 runs.
ATW_START = {2020: '2019-12-20 13:00', 2021: '2020-10-01 01:00'}


def atwater(wy, **extra):
    b = f'{DATA}/atwater/Atwater_WY{wy % 100:02d}_'
    cfg = {
        'name': f'Atwater WY{wy} in situ',
        'site': {'elevation_ft': 8765,
                 'height_file': b + 'inheight.properties.input',
                 'snow_file': b + 'snow.properties.input'},
        'forcing': {'format': 'input',
                    'data_file': b + 'snobal_Data.input',
                    'precip_file': b + 'snobal_PrecipFile.input',
                    'start': ATW_START.get(wy, f'{wy - 1}-10-01 00:00'),
                    'timezone': 'Etc/GMT+7'},
        # the talk's Atwater rule: T_pp = dew point in wet hours
        'precip': {'rain_temperature': 'dewpoint_wet', 'phase': 'table',
                   'density': 'table'},
        'model': {'min_height_above_snow': 0.5},
        'observations': ATW_OBS,
    }
    if wy == 2026:
        cfg['forcing']['window'] = {'start': '2025-11-01 00:00'}
        cfg['precip']['scale'] = 0.956
    return _merge(cfg, extra)


def sasp(wy, **extra):
    b = f'{DATA}/swamp_angel/insitu/SwampAngel_WY{wy % 100:02d}_'
    cfg = {
        'name': f'Swamp Angel WY{wy} in situ',
        'site': {'elevation_m': 3371,
                 'height_file': b + 'inheight.properties.input',
                 'snow_file': b + 'snow.properties.input'},
        'forcing': {'format': 'input',
                    'data_file': b + 'snobal_Data.input',
                    'precip_file': b + 'snobal_PrecipFile.input',
                    'water_year': wy, 'timezone': 'Etc/GMT+7'},
        'precip': {'phase': 'file', 'density': 'file'},
        'model': {'min_height_above_snow': 0.5},
        'observations': SASP_OBS,
    }
    return _merge(cfg, extra)


HRRR = {
    'atwater': ('atwater_hrrr', 'jordan_bilinear_forcing_40.5915_-111.6378',
                {'open': '_nearest_c-1_r0', 'forested': '_nearest'}),
    'sasp': ('swamp_angel/hrrr', 'animas_bilinear_forcing_37.9069_-107.7113',
             {'open': '_nearest_c2_r1', 'forested': '_nearest'}),
}


def hrrr(site, cell, wy):
    """HRRR forcing at the plot. Same heights, observations and window as
    the station run, so only the forcing differs."""
    base = atwater(wy) if site == 'atwater' else sasp(wy)
    folder, stem, suffix = HRRR[site]
    end = '06-30 23:00' if site == 'atwater' else '07-31 23:00'
    cfg = copy.deepcopy(base)
    cfg['name'] = base['name'].replace('in situ', f'HRRR {cell}')
    cfg['forcing'] = {
        'format': 'csv', 'columns': 'hrrr_extract',
        'file': f'{DATA}/{folder}/{cell}/{stem}{suffix[cell]}_wy{wy}.csv',
        'timezone': 'UTC', 'output_timezone': 'Etc/GMT+7',
        'window': {'start': f'{wy - 1}-10-01 00:00', 'end': f'{wy}-{end}'}}
    cfg['precip'] = {'phase': 'file', 'density': 'file'}
    return cfg


def _merge(a, b):
    out = copy.deepcopy(a)
    for k, v in b.items():
        out[k] = _merge(out[k], v) if isinstance(v, dict) and \
            isinstance(out.get(k), dict) else v
    return out


# ---------------------------------------------------------------- scenarios

FIX = {'snowfall_scale': 1.15, 'rho_snow_scale': 1.75,
       'model': {'melt_compaction': {'max_density': 480, 'B': 1.0}}}


def air_temperature_scenarios():
    sc = {}
    for dT in (-2, -1, 1, 2):
        met = {'T_offset': float(dT), 'hold_rh': True, 'lw_with_T': True}
        sc[f'both {dT:+d}C'] = met
        sc[f'energy {dT:+d}C'] = dict(met, rebuild_phase=False)
        sc[f'phase {dT:+d}C'] = {'precip_T_offset': float(dT)}
    return sc


THRESHOLD_DENSITY = {
    **{f'threshold {s:+.1f}C': {'threshold_shift': s}
       for s in (-1.0, -0.5, 0.5, 1.0)},
    **{f'new snow density x{r}': {'rho_snow_scale': r}
       for r in (0.6, 0.8, 1.2, 1.5)},
}


def experiments(extra_cfgs=()):
    atw_all = range(2020, 2027)
    atw_sens = range(2021, 2027)
    E = {
        'full_record': [atwater(w) for w in atw_all]
        + [sasp(w) for w in range(2006, 2026)],
        'compensating': [_merge(atwater(w), {'scenarios': {'fix': FIX}})
                         for w in (2023, 2024, 2025, 2026)]
        + [_merge(sasp(2025), {'scenarios': {'fix': FIX}})],
        'air_temperature': [
            _merge(c, {'scenarios': air_temperature_scenarios()})
            for c in [atwater(w) for w in atw_sens] + list(extra_cfgs)],
        'threshold_density': [
            _merge(c, {'scenarios': THRESHOLD_DENSITY})
            for c in [atwater(w) for w in atw_sens] + list(extra_cfgs)],
        'hrrr': [hrrr(s, c, w) for s in HRRR for c in ('open', 'forested')
                 for w in range(2021, 2025)]
        + [atwater(w) for w in range(2021, 2025)]
        + [sasp(w) for w in range(2021, 2025)],
    }
    return E


# ---------------------------------------------------------------------- run

KEEP = ['run', 'swe_peak', 'swe_peak_date', 'swe_melt_out_date',
        'depth_peak_m', 'depth_peak_date', 'depth_mean_m',
        'depth_melt_out_date', 'precip_mm', 'snowfall_mm', 'snow_fraction',
        'rain_on_snow_mm', 'sublimation_evaporation_mm',
        'closure_residual_mm', 'neutral_stability_steps']


def _one(cfg):
    cfg = dict(cfg, output={'dir': os.path.join(OUT, 'runs'),
                            'figures': False})
    try:
        r = sb.run_config(cfg, verbose=False, write=False)
    except Exception as e:                       # report, keep going
        return pd.DataFrame([{'run': cfg['name'], 'error': str(e)[:200]}])
    s = r.summary.reset_index()
    obs = [c for c in s.columns if c.startswith(('depth_', 'swe_', 'pits_'))
           and any(t in c for t in ('_bias', '_rmse', '_r', '_peak_obs',
                                    '_peak_error', '_error_days', '_n_obs'))]
    return s[['scenario'] + [c for c in KEEP + obs if c in s.columns]]


def relative(df, cols=('swe_peak', 'depth_peak_m', 'depth_mean_m')):
    """Percent change of each scenario from its run's baseline."""
    base = df[df.scenario == 'baseline'].set_index('run')
    for c in cols:
        df[f'{c}_change_pct'] = 100 * (
            df[c] / df['run'].map(base[c]) - 1).round(4)
    return df


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('which', nargs='*', help='experiments to run')
    ap.add_argument('--extra', nargs='*', default=[],
                    help='extra site configs (YAML) for the sensitivity runs')
    ap.add_argument('--processes', type=int, default=None)
    a = ap.parse_args(argv)
    extra = [load_config(p) for p in a.extra]
    for c in extra:
        c.pop('scenarios', None)
    E = experiments(extra)
    todo = a.which or list(E)
    os.makedirs(OUT, exist_ok=True)
    with Pool(a.processes) as pool:
        for name in todo:
            print(f'== {name}: {len(E[name])} configuration(s)')
            parts = pool.map(_one, E[name])
            df = pd.concat(parts, ignore_index=True)
            if name != 'full_record' and 'swe_peak' in df:
                df = relative(df)
            p = os.path.join(OUT, f'{name}.csv')
            df.to_csv(p, index=False)
            print(f'   wrote {p} ({len(df)} rows)')
            if 'error' in df and df['error'].notna().any():
                print(df.loc[df['error'].notna(), ['run', 'error']])
    if 'air_temperature' in todo:
        from plot_air_temperature import plot
        plot(os.path.join(OUT, 'air_temperature.csv'),
             os.path.join(OUT, 'air_temperature.png'))
        print(f'   wrote {os.path.join(OUT, "air_temperature.png")}')


if __name__ == '__main__':
    sys.path.insert(0, HERE)
    main()
