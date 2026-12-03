#!/usr/bin/env python3
"""
Remove observations where the controls are frozen, and SSH/SST over the shelf.

    python mask_obs_frozen_band.py [BND_LR] [MIN_DEPTH]      defaults: 3  200.

The domain's southern and eastern edges are closed walls cut through open ocean
(no obcs/rbcs).  The control weights are x1e5 (sigma / 316) in a band along those
two walls, so the controls there are frozen.  Observations inside that band can
only be fitted through the free controls just outside it, which shows up as a
spike in the gradient and in the applied adjustment next to the band edge.
This script writes masked copies of every observation file:

    band   = southern BND_LR LR rows + eastern BND_LR LR columns
           = southern 4*BND_LR HR rows + eastern 4*BND_LR HR columns
    shelf  = HR Depth < MIN_DEPTH                 (SSH and SST only, as RADS
                                                  already does in make_rads_obs.py)

  dataset   input (unchanged)                                  removed where      how
  SWOT      swot_obsfit_cycles_9thru11_labsea_L3v3_sigmaL.nc   band | shelf       obs_val = obs_uncert = -9999
  RADS      rads_j3_3a_6a_20240101_20240308.nc                 band | shelf       obs_val = obs_uncert = -9999
  Argo      ARGO_WO_2024_PFL_D_labsea_splitcost.nc             band               prof_[TS]weight = 0
  SST (HR)  REMSS_MWIROI_err_v5p1_mean_20240104_63d            band | shelf       err = -9999
  SST (LR)  REMSS_MWIROI_err_v5p1_mean_20240104_63d_lr         band | shelf(LR)   err = -9999

Outputs carry the suffix _bnd{BND_LR} (Argo) or _bnd{BND_LR}_d{MIN_DEPTH} (the
rest), next to the inputs in input_binaries_{hires,lores}/.  The LR leg reads the
same SWOT/RADS/Argo NetCDF files as the HR leg (link_lores.sh links them from
input_binaries_hires/), so one masked file serves both.

Conventions relied on:
  - obsfit_cost.F: obs_uncert <= 0 drops a sample from the cost; obs_val == -9999
    also drops it from the global SSH offset (swot_to_obsfit_labsea_v2.ipynb).
  - ecco_readwei (ecco_toolbox.F): err < -9900 -> weight 0.
  - pkg/profiles: prof_[TS]weight = 0 drops the level from the cost.
  - a sample belongs to the HR cell that contains it, floor((x - x0)*12), the
    rule make_rads_obs.py uses, so the depth test is identical across datasets.
  - LR SST cell is "shelf" when at least half of its wet HR area is shelf; the
    band needs no such rule because 4*BND_LR HR cells is exactly BND_LR LR cells.

Grids: grid_hires_cleanbathy and grid_lores_cleanbathy_v2, the pair the current
optimizations use (bathy_cleaned.bin / bathy_cleaned_96x120.bin; v2 has the same
hFacC as grid_lores_cleanbathy plus maskCtrlC).  The LR wet mask is asserted to be
the any-wet 4x4 coarsening of the HR one at every level.
"""
import os
import shutil
import sys

import netCDF4 as nc
import numpy as np

from machine_config import DIRROOT, ROOTDIR, add_mitgcmutils

add_mitgcmutils()
from MITgcmutils import rdmds  # noqa: E402

BND_LR = int(sys.argv[1]) if len(sys.argv) > 1 else 3
MIN_DEPTH = float(sys.argv[2]) if len(sys.argv) > 2 else 200.
FAC = 4
BND_HR = FAC * BND_LR
SPVAL = -9999.

HR_GRID = DIRROOT + 'grid_hires_cleanbathy/'
LR_GRID = DIRROOT + 'grid_lores_cleanbathy_v2/'
HR_DIR = os.path.join(ROOTDIR, 'input_binaries_hires')
LR_DIR = os.path.join(ROOTDIR, 'input_binaries_lores')

sfx_b = f'_bnd{BND_LR}'
sfx_bd = f'_bnd{BND_LR}_d{MIN_DEPTH:.0f}'

# --- grids and masks ----------------------------------------------------------
xc, yc = rdmds(HR_GRID + 'XC'), rdmds(HR_GRID + 'YC')
depth = rdmds(HR_GRID + 'Depth')
hf_hr = rdmds(HR_GRID + 'hFacC')
ra_hr = rdmds(HR_GRID + 'RAC')
hf_lr = rdmds(LR_GRID + 'hFacC')
ny, nx = xc.shape
nyl, nxl = ny // FAC, nx // FAC
assert hf_lr.shape[1:] == (nyl, nxl)
assert np.array_equal((hf_hr > 0).reshape(-1, nyl, FAC, nxl, FAC).any((2, 4)), hf_lr > 0), \
    'LR wet mask is not the coarsening of the HR one -- wrong grid pair'
assert np.allclose(np.diff(xc[0]), 1 / 12, atol=1e-4) and np.allclose(np.diff(yc[:, 0]), 1 / 12, atol=1e-4)
x0, y0 = xc[0, 0] - 1 / 24, yc[0, 0] - 1 / 24

wet_hr = hf_hr[0] > 0
band_hr = np.zeros((ny, nx), bool)
band_hr[:BND_HR, :] = True
band_hr[:, nx - BND_HR:] = True
shelf_hr = depth < MIN_DEPTH

band_lr = np.zeros((nyl, nxl), bool)
band_lr[:BND_LR, :] = True
band_lr[:, nxl - BND_LR:] = True
assert np.array_equal(band_hr.reshape(nyl, FAC, nxl, FAC).all((1, 3)), band_lr)
area = np.where(wet_hr, hf_hr[0] * ra_hr, 0.)
blk = lambda f: f.reshape(nyl, FAC, nxl, FAC).sum((1, 3))
shelf_lr = blk(area * shelf_hr) >= 0.5 * np.maximum(blk(area), 1e-30)

print(f'band: {BND_LR} LR = {BND_HR} HR cells (south rows, east columns); shelf: Depth < {MIN_DEPTH:.0f} m')
print(f'  HR wet surface cells: band {(band_hr & wet_hr).sum()}, shelf {(shelf_hr & wet_hr).sum()}, '
      f'either {((band_hr | shelf_hr) & wet_hr).sum()} of {wet_hr.sum()}')


def cell(lon, lat):
    """HR cell containing each point (make_rads_obs.py rule); -1 outside."""
    i = np.floor((np.asarray(lon) % 360 - x0) * 12).astype(int)
    j = np.floor((np.asarray(lat) - y0) * 12).astype(int)
    inside = (i >= 0) & (i < nx) & (j >= 0) & (j < ny)
    return np.where(inside, j, 0), np.where(inside, i, 0), inside


def copy_nc(src, dst):
    if os.path.exists(dst):
        raise SystemExit(f'refusing to overwrite {dst}')
    shutil.copyfile(src, dst)
    return nc.Dataset(dst, 'r+')


def note(ds, what):
    ds.setncattr('frozen_band_mask',
                 f'{what}; band = south {BND_HR} rows + east {BND_HR} cols of the HR grid '
                 f'({BND_LR} LR); mappings/mask_obs_frozen_band.py')


# --- obsfit files (SWOT, RADS) --------------------------------------------------
def mask_obsfit(name, use_shelf):
    src = os.path.join(HR_DIR, name + '.nc')
    dst = os.path.join(HR_DIR, name + (sfx_bd if use_shelf else sfx_b) + '.nc')
    ds = copy_nc(src, dst)
    lon, lat = ds['sample_lon'][:].filled(np.nan), ds['sample_lat'][:].filled(np.nan)
    val = ds['obs_val'][:].filled(np.nan)
    unc = ds['obs_uncert'][:].filled(np.nan)
    assert val.shape == lon.shape, 'expected one sample per obs (iOBS == iSAMPLE)'
    j, i, inside = cell(lon, lat)
    drop = inside & (band_hr[j, i] | (use_shelf & shelf_hr[j, i]))
    live = np.isfinite(unc) & (unc > 0) & (val > SPVAL + 1)
    n_b = (live & inside & band_hr[j, i]).sum()
    n_s = (live & inside & shelf_hr[j, i] & ~band_hr[j, i]).sum() if use_shelf else 0
    val[drop] = SPVAL
    unc[drop] = SPVAL
    ds['obs_val'][:] = val
    ds['obs_uncert'][:] = unc
    note(ds, 'obs_val = obs_uncert = -9999 in band' + (f' and where Depth < {MIN_DEPTH:.0f} m' if use_shelf else ''))
    ds.close()
    print(f'{os.path.basename(dst)}: of {live.sum()} live samples, removed {n_b} in band'
          + (f' + {n_s} on shelf' if use_shelf else '') + f' -> {live.sum() - n_b - n_s} left')
    return dst


mask_obsfit('swot_obsfit_cycles_9thru11_labsea_L3v3_sigmaL', use_shelf=True)
mask_obsfit('rads_j3_3a_6a_20240101_20240308', use_shelf=True)   # shelf already removed upstream

# --- Argo -----------------------------------------------------------------------
name = 'ARGO_WO_2024_PFL_D_labsea_splitcost'
dst = os.path.join(HR_DIR, name + sfx_b + '.nc')
ds = copy_nc(os.path.join(HR_DIR, name + '.nc'), dst)
j, i, inside = cell(ds['prof_lon'][:].filled(np.nan), ds['prof_lat'][:].filled(np.nan))
drop = inside & band_hr[j, i]
for v in ['prof_Tweight', 'prof_Sweight']:
    w = ds[v][:]
    w[drop, :] = 0.
    ds[v][:] = w
note(ds, 'prof_Tweight = prof_Sweight = 0 for profiles in band')
ds.close()
print(f'{os.path.basename(dst)}: zeroed weights of {drop.sum()} of {len(drop)} profiles')

# --- SST error fields -------------------------------------------------------------
def mask_err(path_in, path_out, drop, wet):
    if os.path.exists(path_out):
        raise SystemExit(f'refusing to overwrite {path_out}')
    e = np.fromfile(path_in, '>f4').reshape(drop.shape)
    live = wet & (e > 0)
    out = np.where(drop, SPVAL, e).astype('>f4')
    out.tofile(path_out)
    print(f'{os.path.basename(path_out)}: {(live & drop).sum()} of {live.sum()} live wet cells set to -9999')


base = 'REMSS_MWIROI_err_v5p1_mean_20240104_63d'
mask_err(os.path.join(HR_DIR, base), os.path.join(HR_DIR, base + sfx_bd),
         band_hr | shelf_hr, wet_hr)
mask_err(os.path.join(LR_DIR, base + '_lr'), os.path.join(LR_DIR, base + sfx_bd + '_lr'),
         band_lr | shelf_lr, hf_lr[0] > 0)
