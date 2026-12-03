#!/usr/bin/env python3
"""
Cap the HR initial-condition prior uncertainty (T and S) level by level, and
write the result as *_p99cap.bin next to the original.  The originals are
never touched.

Why (found 2026-11-30, spinup_comparison/ in the runs root):
  T_wt_fromASTE_HR_removeboundary_v2.bin gives sigma_T = 13 C (max 18.9 C) at
  level k=8 (z = -222 m) in a narrow Labrador-shelf channel near
  58.2N 61.6W, against a k=8 median of 0.55 C and a 99th percentile of 2.6 C;
  the S file gives 5.3 psu there (k=8 p99 0.43 psu).  Every 10-day SWOT
  sigmaL run, HR and MG, at every spin-up year, warmed initial T in that
  cluster -- MG by +27..+31 C, HR8 by +15.6 C and still rising at it0010 --
  because a 2-sigma step there is ~26 C and the genarr3d bounds (-2..40 C)
  never engage.  No other level has an outlier tail like k=8 (T) and
  k=8 / k=11 (S).

Cap:  sigma_capped(k) = min(sigma(k), P_k),   P_k = PCTL-th percentile of
      sigma over wet cells with w > 0 at level k (default PCTL = 99).
      w_capped = 1 / sigma_capped^2.  Cells with w <= 0 or dry are copied
      unchanged.  A per-level percentile is used because sigma legitimately
      falls ~15x from the surface to the abyss, so one global cap would be
      either useless at depth or crippling near the surface.

Afterwards rebuild the LR files from these with
      python make_lr_weights_from_hr.py --suffix _p99cap
so that Sigma_LR = R Sigma_HR P still holds.

Usage:  python make_capped_ts_weights.py [--pctl 99]
"""

import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from machine_config import ROOTDIR, DIRROOT, add_mitgcmutils
add_mitgcmutils()
from MITgcmutils import rdmds

HR_GRID = DIRROOT + 'grid_hires_cleanbathy'
WDIR = ROOTDIR + '/input_weights_hires/'
FILES = ['T_wt_fromASTE_HR_removeboundary_v2.bin',
         'S_wt_fromASTE_HR_removeboundary_v2.bin']


def main(pctl):
    hf = np.asarray(rdmds(HR_GRID + '/hFacC'), dtype='f8')
    nz, ny, nx = hf.shape
    for fin in FILES:
        src = WDIR + fin
        fout = fin.replace('.bin', '_p99cap.bin')
        assert fout != fin
        n = os.path.getsize(src)
        assert n == nz * ny * nx * 8, 'expected >f8 (%d bytes), got %d' % (nz * ny * nx * 8, n)
        w = np.fromfile(src, dtype='>f8').reshape(nz, ny, nx)
        wc = w.copy()
        print('\n=== %s -> %s   (cap at per-level p%g of sigma)' % (fin, fout, pctl))
        print('  k   n_wet   sig_p%-5g  sig_max_old  n_capped  max_reduction' % pctl)
        ntot = 0
        for k in range(nz):
            m = (hf[k] > 0) & (w[k] > 0)
            if not m.any():
                continue
            s = 1.0 / np.sqrt(w[k][m])
            cap = np.percentile(s, pctl)
            over = s > cap
            # rewrite only the capped cells, so every other value stays
            # bit-identical to the original file
            vals = w[k][m].copy()
            vals[over] = 1.0 / cap ** 2
            wc[k][m] = vals
            ntot += int(over.sum())
            print(' %2d %7d %10.4f %12.4f %9d %10.2fx'
                  % (k, m.sum(), cap, s.max(), over.sum(), s.max() / cap))
        assert np.isfinite(wc).all() and (wc >= w).all()
        changed = wc != w
        print('  cells changed: %d (all wet, all raised)' % int(changed.sum()))
        assert int(changed.sum()) == ntot
        dst = WDIR + fout
        if os.path.exists(dst):
            print('  overwriting previous %s' % fout)
        wc.astype('>f8').tofile(dst)
        print('  capped %d cells; wrote %s (%d bytes)' % (ntot, dst, os.path.getsize(dst)))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--pctl', type=float, default=99.0)
    main(ap.parse_args().pctl)
