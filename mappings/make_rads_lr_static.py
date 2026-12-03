#!/usr/bin/env python3
"""
Build the LR (1/3 deg) nadir-altimetry files for cost_gencost_sshv4 by
RESTRICTING the HR ones written by make_rads_obs.py.  Same scheme as
make_sst_lr_static.py; see that file for the derivation.  Run once per window.

The same routine (sshv4) runs at HR and LR, with

    mult_gencost(LR) = FAC**2 * mult_gencost(HR)          (16 for 1/12 -> 1/3)

and a per-altimeter, coverage-aware sigma_LR so that FAC^2/sigma_LR^2 equals,
on average over the window, the exact LR weight W_C = n_C / sigma_HR^2
(n_C = HR cells of the block observed that day).  This matters far more for
along-track data than for SST: a track crosses only ~3 of the 16 HR cells in a
block, so a plain FAC^2 with sigma_LR = sigma_HR overweights LR altimetry ~5.4x
(tested Dec 2026, gradient-forcing error ~4).  Coverage-aware: total weight
1.00x, forcing error 0.19-0.24.  sigma_LR comes out ~7 cm for sigma_HR = 3 cm.

Outputs (input_binaries_lores/, big-endian float32, full Ny_lr x Nx_lr):
  rads_<sat>_ssh_labsea_96x120_<YEAR>
      366 daily records, record 1 = Jan 1 (as sshv4 reads at HR), total SSH in
      cm, plain mean of the observed HR cells in each block, -9999 elsewhere.
      data.ecco datafile name: 'rads_<sat>_ssh_labsea_96x120'.
  rads_<sat>_err_<yyyymmdd>_<n>d_96x120.bin
      1 record, sigma_LR in m, -9999 where the block is never observed in the
      window (weight 0).  Window-specific.

Usage (conda env py38):
  python make_rads_lr_static.py [WIN_START] [WIN_DAYS] [YEAR] [FAC]
defaults: 2024-01-04 (= startDate_1), 63, 2024, 4
"""
import datetime as dt
import os
import sys

import numpy as np
from machine_config import ROOTDIR, DIRROOT, add_mitgcmutils
add_mitgcmutils()
from MITgcmutils import rdmds

win_start = dt.date.fromisoformat(sys.argv[1]) if len(sys.argv) > 1 else dt.date(2024, 1, 4)
win_days = int(sys.argv[2]) if len(sys.argv) > 2 else 63
year = int(sys.argv[3]) if len(sys.argv) > 3 else 2024
FAC = int(sys.argv[4]) if len(sys.argv) > 4 else 4

SATS = ['j3', '6a', '3a']          # sshv4 slots tp, ers, gfo
SIGMA_HR = 0.03                    # m, every HR obs (slaerr_03m.bin)
HR_GRID = DIRROOT + 'grid_hires_cleanbathy/'
LR_GRID = DIRROOT + 'grid_lores_cleanbathy_v2/'
HR_DIR = os.path.join(ROOTDIR, 'input_binaries_hires')
LR_DIR = os.path.join(ROOTDIR, 'input_binaries_lores')
spval = -9999.

wet_hr = rdmds(HR_GRID + 'hFacC')[0] > 0
wet_lr = rdmds(LR_GRID + 'hFacC')[0] > 0
NYH, NXH = wet_hr.shape
NY, NX = NYH // FAC, NXH // FAC
assert wet_lr.shape == (NY, NX)
assert (wet_hr.reshape(NY, FAC, NX, FAC).any(axis=(1, 3)) == wet_lr).all(), \
    f'LR surface mask is not the {FAC}x{FAC} coarsening of the HR one'


def bsum(a):
    return a.reshape(a.shape[:-2] + (NY, FAC, NX, FAC)).sum(axis=(-3, -1))


ndays = (dt.date(year + 1, 1, 1) - dt.date(year, 1, 1)).days
i0 = (win_start - dt.date(year, 1, 1)).days
tag = f'{win_start:%Y%m%d}_{win_days}d'
print(f'FAC {FAC}, LR {NY}x{NX}, window {win_start} + {win_days} d, sigma_HR {SIGMA_HR} m')

for sat in SATS:
    hr = np.fromfile(os.path.join(HR_DIR, f'rads_{sat}_ssh_labsea_{year}'), '>f4').reshape(ndays, NYH, NXH)
    valid = (hr > -9000.) & wet_hr[None]
    n = bsum(valid.astype('f8'))                                   # (ndays, NY, NX)
    s = bsum(np.where(valid, hr.astype('f8'), 0.))
    obs_lr = np.where((n > 0) & wet_lr[None], s / np.maximum(n, 1), spval).astype('>f4')
    fo = os.path.join(LR_DIR, f'rads_{sat}_ssh_labsea_{NY}x{NX}_{year}')
    obs_lr.tofile(fo)
    assert os.path.getsize(fo) == ndays * NY * NX * 4

    nw = n[i0:i0 + win_days]
    has = nw > 0
    W = nw / SIGMA_HR**2                                           # exact daily LR weight
    cnt = has.sum(0)
    Wbar = np.where(cnt > 0, W.sum(0) / np.maximum(cnt, 1), 0.)
    sig_lr = np.where((Wbar > 0) & wet_lr, np.sqrt(FAC**2 / np.where(Wbar > 0, Wbar, 1.)), spval)
    fe = os.path.join(LR_DIR, f'rads_{sat}_err_{tag}_{NY}x{NX}.bin')
    sig_lr.astype('>f4').tofile(fe)

    ok = sig_lr > 0
    Wa = np.where(has, FAC**2 / np.where(ok, sig_lr, 1.)[None] ** 2, 0.)
    q = Wa[has] / W[has]
    plain = (FAC**2 / SIGMA_HR**2) * has.sum() / W[has].sum()
    print(f'{sat}: wrote {os.path.basename(fo)} ({(n > 0).sum()} LR block-days in {year}) and {os.path.basename(fe)}')
    print(f'    window: {has.sum()} block-days, {ok.sum()} LR cells ever observed, '
          f'HR cells per observed block-day mean {nw[has].mean():.2f}')
    print(f'    sigma_LR median {np.median(sig_lr[ok]) * 100:.1f} cm (p10 {np.percentile(sig_lr[ok], 10) * 100:.1f}, '
          f'p90 {np.percentile(sig_lr[ok], 90) * 100:.1f});  total weight vs exact: coverage-aware '
          f'{Wa.sum() / W.sum():.3f}, plain FAC^2 {plain:.2f};  per block-day ratio p10/50/90 '
          f'{np.percentile(q, 10):.2f}/{np.median(q):.2f}/{np.percentile(q, 90):.2f}')
print(f'-> mult_gencost(LR) = {FAC**2} x mult_gencost(HR) for sshv4-tp/ers/gfo in input_adlo/data.ecco')
