#!/usr/bin/env python3
"""
Build the LR (1/3 deg) SST obs and error files for cost_gencost_sstv4 by
RESTRICTING the HR (1/12 deg) REMSS MW+IR OI files.  Run once per assimilation
window, after map_remss_mw_ir_to_hr.py (in /scratch/shoshi/sst_remss_data).

The same routine (sstv4) runs at HR and LR, and the LR term is scaled up with

    mult_gencost(LR) = FAC**2 * mult_gencost(HR)          (16 for 1/12 -> 1/3)

Why: the HR cost is a plain sum over HR cells, J_HR = sum_c w_c d_c^2 with
w = 1/sigma^2 and d = model - obs.  For the LR gradient to be the HR one
restricted to the LR controls, the LR term must be forced by the BLOCK SUM of
the HR forcing, i.e. carry weight W_C = sum_{c in C} w_c on the weighted block
mean of the misfit.  In a fully observed block W_C = FAC^2 / sigma^2, which is
the FAC^2 in mult_gencost.  Where only some of the FAC^2 HR cells have an obs
(ice edge, coast) the true W_C is smaller, and that changes daily; sstv4 reads
its errfile once, so this file carries the TIME-MEAN coverage instead:

    Wbar_C   = mean over window days with obs of  sum_{c in C, obs valid} 1/sigma_c^2
    sigma_LR = sqrt( FAC^2 / Wbar_C )

In the interior this equals the area-weighted block mean of sigma_HR; it is
larger where the block is usually only partly observed.  Tested against the
exact block-sum weighting with run_hi_63days_diags as the model state
(Dec 2026): J_LR/J_exact 1.004, gradient forcing rel. L2 error 0.11,
correlation 0.994.  All of the remaining error is in ice-edge/coastal blocks.
Using plain FAC^2 with the area-mean sigma gave 1.047 / 0.19 / 0.984.

Outputs (big-endian float32, full Ny_lr x Nx_lr grid, -9999 = no value):
  input_binaries_lores/REMSS_MWIROI_v5p1_daily_lr_<YEAR>
      one record per calendar day, record 1 = Jan 1 (same layout sstv4 reads
      at HR); plain mean of the valid HR obs in each LR block.  sstv4 appends
      _<YEAR> itself, so data.ecco names it 'REMSS_MWIROI_v5p1_daily_lr'.
  input_binaries_lores/REMSS_MWIROI_err_v5p1_mean_<yyyymmdd>_<n>d_lr
      one record, sigma_LR as above.  Window-specific, like the HR file.

Usage (conda env py38):
  python make_sst_lr_static.py [WIN_START] [WIN_DAYS] [YEAR] [FAC]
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

HR_GRID = DIRROOT + 'grid_hires_cleanbathy/'
LR_GRID = DIRROOT + 'grid_lores_cleanbathy_v2/'
HR_DIR = os.path.join(ROOTDIR, 'input_binaries_hires')
LR_DIR = os.path.join(ROOTDIR, 'input_binaries_lores')

tag = f'{win_start:%Y%m%d}_{win_days}d'
hr_obs = os.path.join(HR_DIR, f'REMSS_MWIROI_v5p1_daily_{year}')
hr_sig = os.path.join(HR_DIR, f'REMSS_MWIROI_err_v5p1_mean_{tag}')
lr_obs = os.path.join(LR_DIR, f'REMSS_MWIROI_v5p1_daily_lr_{year}')
lr_sig = os.path.join(LR_DIR, f'REMSS_MWIROI_err_v5p1_mean_{tag}_lr')
spval = -9999.

# --- grids
wet_hr = rdmds(HR_GRID + 'hFacC')[0] > 0
wet_lr = rdmds(LR_GRID + 'hFacC')[0] > 0
NYH, NXH = wet_hr.shape
NY, NX = NYH // FAC, NXH // FAC
assert wet_lr.shape == (NY, NX), (wet_hr.shape, wet_lr.shape, FAC)
assert (wet_hr.reshape(NY, FAC, NX, FAC).any(axis=(1, 3)) == wet_lr).all(), \
    f'LR surface mask is not the {FAC}x{FAC} coarsening of the HR one'


def bsum(a):
    """Block sum over FAC x FAC HR cells; works on (..., NYH, NXH)."""
    return a.reshape(a.shape[:-2] + (NY, FAC, NX, FAC)).sum(axis=(-3, -1))


# --- inputs
ndays = (dt.date(year + 1, 1, 1) - dt.date(year, 1, 1)).days
obs = np.fromfile(hr_obs, '>f4').reshape(ndays, NYH, NXH)
sig = np.fromfile(hr_sig, '>f4').reshape(NYH, NXH).astype('f8')
print(f'HR obs {hr_obs} ({ndays} recs)\nHR sigma {hr_sig}\nFAC {FAC}, LR {NY}x{NX}, LR wet {wet_lr.sum()}')

# --- LR obs: plain mean of valid HR obs per block, every day of the year
with open(lr_obs, 'wb') as f:
    for d in range(ndays):
        o = obs[d].astype('f8')
        v = (o > -9000.) & wet_hr
        n = bsum(v.astype('f8'))
        s = bsum(np.where(v, o, 0.))
        out = np.where((n > 0) & wet_lr, s / np.maximum(n, 1), spval)
        out.astype('>f4').tofile(f)
assert os.path.getsize(lr_obs) == ndays * NY * NX * 4

# --- LR sigma: time-mean coverage-weighted block sum of HR weights over the window
i0 = (win_start - dt.date(year, 1, 1)).days
win = slice(i0, i0 + win_days)
v = (obs[win] > -9000.) & wet_hr[None] & (sig > 0)[None]
w = np.where(v, 1. / np.where(sig > 0, sig, 1.)[None] ** 2, 0.)
W = bsum(w)                                    # exact daily LR weight, (win_days, NY, NX)
has = W > 0
cnt = has.sum(0)
Wbar = np.where(cnt > 0, W.sum(0) / np.maximum(cnt, 1), 0.)
sig_lr = np.where((Wbar > 0) & wet_lr, np.sqrt(FAC**2 / np.where(Wbar > 0, Wbar, 1.)), spval)
sig_lr.astype('>f4').tofile(lr_sig)
assert os.path.getsize(lr_sig) == NY * NX * 4

# --- checks
A = rdmds(HR_GRID + 'RAC') * (wet_hr & (sig > 0))
sig_area = bsum(A * np.where(sig > 0, sig, 0.)) / np.where(bsum(A) > 0, bsum(A), 1.)
ok = sig_lr > 0
r = sig_lr[ok] / sig_area[ok]
Wapprox = np.where(has, FAC**2 / np.where(ok, sig_lr, 1.)[None] ** 2, 0.)
q = Wapprox[has] / W[has]
print(f'wrote {lr_obs}  ({ndays} recs x {NY} x {NX}, >f4)')
print(f'wrote {lr_sig}  (1 rec x {NY} x {NX}, >f4)')
print(f'  window {win_start} .. {win_start + dt.timedelta(days=win_days - 1)}: '
      f'{ok.sum()} LR cells with obs; {has.sum()} LR block-days, '
      f'{(has & (bsum(v.astype("f8")) < bsum(wet_hr[None].astype("f8")))).sum()} only partly observed')
print(f'  sigma_LR median {np.median(sig_lr[ok]):.3f} (HR sigma median {np.median(sig[sig > 0]):.3f}); '
      f'sigma_LR / area-mean sigma_HR: median {np.median(r):.3f}, p90 {np.percentile(r, 90):.3f}, max {r.max():.2f}')
print(f'  FAC^2/sigma_LR^2 vs exact daily W: total {Wapprox.sum() / W.sum():.4f}, '
      f'per block-day median {np.median(q):.3f}, p10 {np.percentile(q, 10):.3f}, p90 {np.percentile(q, 90):.3f}')
print(f'  -> set mult_gencost(LR) = {FAC**2} x mult_gencost(HR) in input_adlo/data.ecco')
