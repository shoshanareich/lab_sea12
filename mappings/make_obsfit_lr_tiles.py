import numpy as np
import xarray as xr
import os
import sys
import glob
import xmitgcm

from machine_config import DIRROOT, add_mitgcmutils
add_mitgcmutils()
from MITgcmutils import rdmds

#fname = 'swot_obsfit_cycles_9thru11_labsea_L3v3'
#fnames = [fname, 'ad'+fname]

iter = sys.argv[1]
ext = sys.argv[2]
rundirs = sys.argv[3]
fname = sys.argv[4]
fnames = [fname, 'ad'+fname]

# --- optional LR tiling / grid overrides (defaults = 1/3 deg: 5x4 tiles) ---
#     argv 5=npx_lr  6=npy_lr  7=LR grid dir  8=LR grid dir holding hFacC
npx_lr_arg = int(sys.argv[5]) if len(sys.argv) > 5 else 5
npy_lr_arg = int(sys.argv[6]) if len(sys.argv) > 6 else 4
lr_grid    = sys.argv[7]      if len(sys.argv) > 7 else 'grid_lores'
lr_bathy   = sys.argv[8]      if len(sys.argv) > 8 else 'grid_lores_cleanbathy'
print(f'LR tiling: npx_lr={npx_lr_arg} npy_lr={npy_lr_arg} lr_grid={lr_grid} lr_bathy={lr_bathy}')

root_dir = DIRROOT

run_dir = rundirs + '/run_adhi_it' + iter + ext + '/'


def follow_namelist(name, nml):
    """The driver may pass a file name that data.obsfit has since replaced.
    Convention: the old entry is kept commented out, e.g.
        # obsfitFiles(2) = 'old_name',
          obsfitFiles(2) = 'new_name',
    so look up the slot k the name was (or is) in and return the ACTIVE
    obsfitFiles(k).  Returns None if the name is not in data.obsfit."""
    import re
    pat = re.compile(r"^\s*(#?)\s*obsfitFiles\((\d+)\)\s*=\s*'([^']*)'", re.I)
    slot, active = None, {}
    with open(nml) as fh:
        for line in fh:
            m = pat.match(line)
            if not m:
                continue
            commented, k, val = m.group(1) == '#', int(m.group(2)), m.group(3)
            if val == name:
                slot = k
            if not commented:
                active[k] = val
    return active.get(slot)


forward_files = sorted(glob.glob(f"{run_dir}{fname}.*.equi.nc"))
if not forward_files and os.path.exists(run_dir + 'data.obsfit'):
    new = follow_namelist(fname, run_dir + 'data.obsfit')
    if new and new != fname:
        print(f"make_obsfit_lr_tiles: no {fname}.*.equi.nc in {run_dir}; data.obsfit now "
              f"names this slot '{new}' -- using that instead")
        fname = new
        fnames = [fname, 'ad' + fname]
        forward_files = sorted(glob.glob(f"{run_dir}{fname}.*.equi.nc"))
if not forward_files:
    raise SystemExit(f"make_obsfit_lr_tiles: no {fname}.*.equi.nc in {run_dir}")
all_tile_datasets = []

### combine all equi files
for f_path in forward_files:
    # Extract the tile string (e.g., '003.001') from the filename
    tile_suffix = ".".join(os.path.basename(f_path).split('.')[1:3])
    ad_path = os.path.join(run_dir , f"ad{fname}.{tile_suffix}.equi.nc")

    # Load Forward
    ds_fwd = xr.open_dataset(f_path)

    if os.path.exists(ad_path):
        # Load Adjoint and rename variables
        ds_ad = xr.open_dataset(ad_path)
        rename_dict = {v: f"ad{v}" for v in ds_ad.data_vars if v != 'sample_ind_glob'}
        ds_ad = ds_ad.rename(rename_dict)

        # Merge on iSAMPLE (since they share local indexing within the same high-res tile)
        # We ensure they align on sample_ind_glob 
        combined_tile = xr.merge([ds_fwd, ds_ad.drop_vars('sample_ind_glob', errors='ignore')])
    else:
        # If adjoint is missing for this tile, fill with zeros to maintain structure
        combined_tile = ds_fwd.copy()
        for v in ds_fwd.data_vars:
            if v != 'sample_ind_glob':
                combined_tile[f"ad{v}"] = xr.zeros_like(ds_fwd[v])

    # Use the global index as the coordinate for the upcoming concatenation
    combined_tile = combined_tile.assign_coords(iSAMPLE=combined_tile.sample_ind_glob.values.astype(int))
    all_tile_datasets.append(combined_tile)

# Combine everything into one master dataset
hr_all = xr.concat(all_tile_datasets, dim='iSAMPLE').sortby('iSAMPLE')

### load grid info
grid_dir_lr = root_dir + lr_grid + '/'
grid_lr = xmitgcm.open_mdsdataset(grid_dir_lr, grid_dir=grid_dir_lr, iters=None)
hfacc_lr = rdmds(root_dir + lr_bathy + '/' + 'hFacC')
grid_lr.hFacC.values = hfacc_lr

xc_lr = rdmds(grid_dir_lr + 'XC')
yc_lr = rdmds(grid_dir_lr + 'YC')
ny, nx = xc_lr.shape
# LR tiling only 
# The HR tiling (32x32) does not enter this script 
tile_size = 24

npx_lr = npx_lr_arg
npy_lr = npy_lr_arg


### Build lr_ocean_map
surface_mask = hfacc_lr[0, :, :]
lr_ocean_map = {}
ocean_count = 0
for j in range(npy_lr):
    for i in range(npx_lr):
        tile_id = j * npx_lr + i + 1
        if np.any(surface_mask[j*tile_size:(j+1)*tile_size, i*tile_size:(i+1)*tile_size] > 0):
            ocean_count += 1
            lr_ocean_map[tile_id] = ocean_count


### Map to Lo-Res Tiles
ds_obs = xr.open_dataset(run_dir + fname + '.nc')
hr_indices = hr_all.iSAMPLE.values
ds_obs_sub = ds_obs.isel(iSAMPLE=hr_indices - 1).copy()

lons, lats = ds_obs_sub.sample_lon.values, ds_obs_sub.sample_lat.values
dx = dy = 0.3333333333
assigned_tile_id = np.zeros(len(ds_obs_sub.iSAMPLE), dtype=int)

for j in range(npy_lr):
    for i in range(npx_lr):
        tile_id = j * npx_lr + i + 1
        x1, y1 = xc_lr[j*tile_size, i*tile_size], yc_lr[j*tile_size, i*tile_size]
        x_end = xc_lr[j*tile_size, (i+1)*tile_size] if (i+1)*tile_size < nx else xc_lr[0, -1] + dx
        y_end = yc_lr[(j+1)*tile_size, i*tile_size] if (j+1)*tile_size < ny else yc_lr[-1, 0] + dy

        mask = (lons >= x1) & (lons < x_end) & (lats >= y1) & (lats < y_end)
        wrap = (x_end < x1) & (lons + 360 >= x1) & (lons + 360 < x_end + 360) & (lats >= y1) & (lats < y_end)
        assigned_tile_id[mask | wrap] = tile_id

# Attach metadata to hr_all for grouping
hr_all['obs_LR_tile'] = (['iSAMPLE'], np.array([lr_ocean_map.get(t, -999) for t in assigned_tile_id]))

### Group and Write Out
out_dir = os.path.join(run_dir, 'obs_LR_equi')
os.makedirs(out_dir, exist_ok=True)

vars_to_keep = ['sample_ind_glob', 'mod_val', 'mod_mask']
grouped = hr_all.groupby('obs_LR_tile')

for tile_num, tile_ds in grouped:
    if tile_num <= 0: continue

    tile_str = f"{int(tile_num):03d}.001"

    # --- Write Forward File ---
    fwd_out = tile_ds[vars_to_keep].sortby('sample_ind_glob')
    fwd_out.to_netcdf(os.path.join(out_dir, f"{fname}.{tile_str}.equi.nc"), format='NETCDF4_CLASSIC')

    # --- Write Adjoint File ---
    ad_vars_to_extract = [f"ad{v}" for v in vars_to_keep if v != 'sample_ind_glob']
    rename_map = {f"ad{v}": v for v in vars_to_keep if v != 'sample_ind_glob'}

    ad_out = tile_ds[['sample_ind_glob'] + ad_vars_to_extract].rename(rename_map)
    ad_out = ad_out.sortby('sample_ind_glob')

    ad_out.to_netcdf(os.path.join(out_dir, f"ad{fname}.{tile_str}.equi.nc"), format='NETCDF4_CLASSIC')


