#!/usr/bin/env python3
"""
Build the nadir-altimetry (RADS) observation files for both cost paths from the
along-track RADS extraction in /scratch/shoshi/rads_data/rads_atrack_*_packed_2024.mat
(made by ganeshgopal; SLA referenced to mss_dtu15, inferred Dec 2026):

  Jason-3 (j3), Sentinel-3A (3a), Sentinel-6A (6a).  SARAL is deliberately left out.

Observations are TOTAL SSH = SLA + MDT, with MDT the CNES/CLS field carried by the
SWOT L3 files (the same MDT used for the SWOT obsfit file, ssh = ssha + mdt), so
SWOT and nadir are referenced the same way.  Both obsfit and the edited sshv4
then remove one constant model-obs offset.  Known residual: the SLA uses DTU15
while SWOT's ssha uses a CNES/CLS (Hybrid23-like) MSS; along track the two
differ by ~1.2 cm rms offshore, ~2.3 cm within 50 km of the coast (< sigma).

QC, same for both outputs: |SLA| <= 1 m, inside the HR grid, on a wet HR cell
with model Depth >= 200 m.  sigma = 0.03 m for every point.

Outputs
  input_binaries_hires/mdt_cnescls_swotL3_480x384.bin
      HR MDT (m, >f4), mean of SWOT L3 cycle-9 `mdt` pixels per HR cell, gaps
      filled by nearest wet cell.  Reused if present (argv 3 = 'rebuild').
  input_binaries_hires/rads_j3_3a_6a_<start>_<end>.nc        (pkg/obsfit)
      one observation vector, all three missions, sorted by time; obs_val in m;
      obs_sat = 1 j3 / 2 3a / 3 6a (flag_values/flag_meanings) plus string `sat`;
      obs_sla and obs_mdt kept for diagnostics (obsfit ignores them).
  input_binaries_hires/rads_{j3,6a,3a}_ssh_labsea_<YEAR>       (pkg/ecco sshv4)
      366 daily records (record 1 = Jan 1, = gencost_startdate1), full 384x480,
      >f4, total SSH in CM (sshv4 multiplies by 0.01), mean of the points in each
      HR cell that UTC day, -9999 elsewhere.  Slots: j3 -> sshv4-tp,
      6a -> sshv4-ers, 3a -> sshv4-gfo.  Error file stays slaerr_03m.bin.

Usage (conda env py38):
  python make_rads_obs.py [START] [END] [rebuild]
defaults: 2024-01-01 2024-03-08   (END exclusive; matches the old rads_20240101_20240308)
"""
import datetime as dt
import glob
import os
import sys

import numpy as np
import pandas as pd
import scipy.io as sio
import xarray as xr
from scipy.interpolate import RegularGridInterpolator
from scipy.spatial import cKDTree

from machine_config import ROOTDIR, DIRROOT, add_mitgcmutils
add_mitgcmutils()
from MITgcmutils import rdmds

start = pd.Timestamp(sys.argv[1] if len(sys.argv) > 1 else '2024-01-01')
end = pd.Timestamp(sys.argv[2] if len(sys.argv) > 2 else '2024-03-08')
rebuild_mdt = len(sys.argv) > 3 and sys.argv[3] == 'rebuild'
YEAR = 2024

RADS_DIR = '/scratch/shoshi/rads_data/'
SWOT_L3 = '/scratch/shoshi/swot/L3_aviso/SWOT_L3_LR_SSH_Expert_*.nc'
HR_GRID = DIRROOT + 'grid_hires_cleanbathy/'
OUT = os.path.join(ROOTDIR, 'input_binaries_hires')
MISSIONS = [('j3', 1, 'Jason-3'), ('3a', 2, 'Sentinel-3A'), ('6a', 3, 'Sentinel-6A')]
SIGMA = 0.03
MIN_DEPTH = 200.
MAX_SLA = 1.0
spval = -9999.

# --- HR grid (regular 1/12 deg in lon and lat)
xc, yc = rdmds(HR_GRID + 'XC'), rdmds(HR_GRID + 'YC')
depth = rdmds(HR_GRID + 'Depth')
wet = rdmds(HR_GRID + 'hFacC')[0] > 0
ny, nx = xc.shape
x0, y0 = xc[0, 0] - 1 / 24, yc[0, 0] - 1 / 24
assert np.allclose(np.diff(xc[0]), 1 / 12, atol=1e-4) and np.allclose(np.diff(yc[:, 0]), 1 / 12, atol=1e-4)


def cell(lon, lat):
    i = np.floor((lon % 360 - x0) * 12).astype(int)
    j = np.floor((lat - y0) * 12).astype(int)
    inside = (i >= 0) & (i < nx) & (j >= 0) & (j < ny)
    return np.clip(i, 0, nx - 1), np.clip(j, 0, ny - 1), inside


# --- MDT on the HR grid from the SWOT L3 files
mdt_file = os.path.join(OUT, 'mdt_cnescls_swotL3_480x384.bin')
if os.path.exists(mdt_file) and not rebuild_mdt:
    mdt = np.fromfile(mdt_file, '>f4').reshape(ny, nx).astype('f8')
    print(f'MDT: read {mdt_file}')
else:
    s = np.zeros((ny, nx)); n = np.zeros((ny, nx))
    files = sorted(glob.glob(SWOT_L3))
    for f in files:
        with xr.open_dataset(f) as d:
            lo, la, m = d.longitude.values.ravel(), d.latitude.values.ravel(), d.mdt.values.ravel()
        ok = np.isfinite(lo) & np.isfinite(la) & np.isfinite(m)
        i, j, inside = cell(lo[ok], la[ok])
        np.add.at(s, (j[inside], i[inside]), m[ok][inside])
        np.add.at(n, (j[inside], i[inside]), 1)
    mdt = np.where(n > 0, s / np.maximum(n, 1), np.nan)
    have = np.isfinite(mdt) & wet
    print(f'MDT: {len(files)} SWOT L3 files, {have.sum()}/{wet.sum()} wet HR cells sourced directly, '
          f'{(wet & ~have).sum()} filled by nearest')
    # fill every other cell (wet gaps and land) from the nearest sourced wet cell,
    # so bilinear interpolation near the coast never sees NaN
    jj, ii = np.nonzero(have)
    _, k = cKDTree(np.column_stack([jj, ii])).query(np.column_stack([a.ravel() for a in np.indices((ny, nx))]))
    mdt = np.where(have, mdt, mdt[jj[k], ii[k]].reshape(ny, nx))
    mdt.astype('>f4').tofile(mdt_file)
    print(f'MDT: wrote {mdt_file}')
mdt_at = RegularGridInterpolator((yc[:, 0], xc[0]), mdt, bounds_error=False, fill_value=None)
print(f'MDT over wet cells: {np.min(mdt[wet]):.3f} .. {np.max(mdt[wet]):.3f} m')

# --- along-track points
parts = []
for code, flag, name in MISSIONS:
    a = sio.loadmat(os.path.join(RADS_DIR, f'rads_atrack_{code}_packed_2024.mat'))['ssh']
    t = pd.to_datetime(a[:, 0] - 719529, unit='D')
    lat, lon, sla = a[:, 1], a[:, 2] % 360, a[:, 3]
    i, j, inside = cell(lon, lat)
    keep = inside & (np.abs(sla) <= MAX_SLA) & wet[j, i] & (depth[j, i] >= MIN_DEPTH)
    m = mdt_at(np.column_stack([lat, lon]))
    df = pd.DataFrame({'time': t, 'lat': lat, 'lon': lon, 'sla': sla, 'mdt': m,
                       'i': i, 'j': j, 'flag': flag, 'sat': code})[keep]
    df['ssh'] = df.sla + df.mdt
    print(f'{code}: {len(a)} pts in 2024, {keep.sum()} after QC '
          f'(|sla|>1: {(np.abs(sla) > MAX_SLA).sum()}, off-grid/dry/depth<{MIN_DEPTH:.0f}: '
          f'{(~(inside & wet[j, i] & (depth[j, i] >= MIN_DEPTH))).sum()})')
    parts.append(df)
allpts = pd.concat(parts, ignore_index=True)

# --- pkg/ecco: daily HR fields per mission, full year, cm
day0 = pd.Timestamp(f'{YEAR}-01-01')
ndays = (pd.Timestamp(f'{YEAR + 1}-01-01') - day0).days
for df in parts:
    code = df.sat.iloc[0]
    d = ((df.time - day0) // pd.Timedelta('1D')).values
    s = np.zeros((ndays, ny, nx)); n = np.zeros((ndays, ny, nx))
    np.add.at(s, (d, df.j.values, df.i.values), df.ssh.values * 100.)
    np.add.at(n, (d, df.j.values, df.i.values), 1)
    out = np.where(n > 0, s / np.maximum(n, 1), spval).astype('>f4')
    fn = os.path.join(OUT, f'rads_{code}_ssh_labsea_{YEAR}')
    out.tofile(fn)
    assert os.path.getsize(fn) == ndays * ny * nx * 4
    v = n > 0
    print(f'wrote {fn}: {v.sum()} cell-days ({(n[v] > 1).mean():.0%} with >1 pt), '
          f'{v.any((1, 2)).sum()} days with data, ssh {out[v].min():.1f}..{out[v].max():.1f} cm')

# --- pkg/obsfit: one vector, window only, sorted by time
w = allpts[(allpts.time >= start) & (allpts.time < end)].sort_values('time').reset_index(drop=True)
N = len(w)
ds = xr.Dataset(
    {
        'obs_YYYYMMDD': ('iOBS', w.time.dt.strftime('%Y%m%d').astype(int).values.astype('f8')),
        'obs_HHMMSS': ('iOBS', w.time.dt.strftime('%H%M%S').astype(int).values.astype('f8')),
        'sample_type': ('iSAMPLE', np.full(N, 5, dtype='i8')),
        'sample_lon': ('iSAMPLE', w.lon.values),
        'sample_lat': ('iSAMPLE', w.lat.values),
        'sample_depth': ('iSAMPLE', np.zeros(N, dtype='i8')),
        'obs_val': ('iOBS', w.ssh.values),
        'obs_uncert': ('iOBS', np.full(N, SIGMA)),
        'obs_sat': ('iOBS', w.flag.values.astype('i4')),
        'sat': ('iOBS', w.sat.values.astype(str)),
        'obs_sla': ('iOBS', w.sla.values),
        'obs_mdt': ('iOBS', w.mdt.values),
        'time': ('iOBS', w.time.values),
    },
    coords={'iOBS': np.arange(N), 'iSAMPLE': np.arange(N)},
)
ds.obs_val.attrs.update(units='m', long_name='total SSH = RADS SLA (mss_dtu15) + CNES/CLS MDT from SWOT L3')
ds.obs_uncert.attrs.update(units='m')
ds.obs_sat.attrs.update(long_name='altimeter', flag_values=np.array([m[1] for m in MISSIONS], 'i4'),
                        flag_meanings=' '.join(m[2].replace('-', '_') for m in MISSIONS))
ds.obs_sla.attrs.update(units='m', long_name='RADS SLA relative to mss_dtu15 (diagnostic)')
ds.obs_mdt.attrs.update(units='m', long_name='CNES/CLS MDT from SWOT L3, bilinear on HR grid (diagnostic)')
ds.attrs.update(source='mappings/make_rads_obs.py', missions='j3 3a 6a (no SARAL)',
                qc=f'|SLA|<={MAX_SLA} m, wet HR cell, Depth>={MIN_DEPTH:.0f} m', sigma=f'{SIGMA} m')
fn = os.path.join(OUT, f'rads_j3_3a_6a_{start:%Y%m%d}_{end:%Y%m%d}.nc')
ds.to_netcdf(fn)
counts = w.sat.value_counts().to_dict()
print(f'wrote {fn}: {N} obs {w.time.min():%Y-%m-%d}..{w.time.max():%Y-%m-%d}, {counts}, '
      f'obs_val {w.ssh.min():.3f}..{w.ssh.max():.3f} m')
