#!/usr/bin/env python3
"""
Cap the loose tail of the HR T/S initial-condition prior (xx_genarr3d_weight,
w = 1/sigma^2) and write new files; the inputs are left untouched.  Run
make_lr_weights_from_hr.py afterwards so the LR files inherit the cap.

What is capped (found Dec 2026 in *_HR_removeboundary_v2.bin): every outlier
sits at k=8 (222 m) in narrow shelf troughs where k=8 is the seafloor cell --
Gulf of St Lawrence entrance, Cartwright/Hopedale saddles, one off SW Greenland.
There ASTE's coarser bathymetry has no value and the log-space cubic gap fill
extrapolated: sigma_T up to 18.9 K (median 8.7 K over those cells vs 1.3 K at
k=7 above), sigma_S up to 5.3 psu.  Every other level is smooth and tops out at
4.185 K / 1.699 psu, and no cell is >3x its 7x7 neighbourhood median, so this is
a patch, not isolated spikes.

Cap = the largest sigma on any level other than the offending one, so nothing
outside the patch changes:  sigma_T <= 4.185 K,  sigma_S <= 1.70 psu.  The
boundary band (sigma ~0.005 K / 0.0015 psu) and land values are untouched.

Changing the weights reinterprets the control vector: start a fresh run at
iteration 0 with coldstart.
"""
import os
import sys

import numpy as np
from machine_config import ROOTDIR, DIRROOT, add_mitgcmutils
add_mitgcmutils()
from MITgcmutils import rdmds

W_DIR = os.path.join(ROOTDIR, 'input_weights_hires')
FIELDS = {   # field: (input, output, sigma cap)
    'T': ('T_wt_fromASTE_HR_removeboundary_v2.bin', 'T_wt_fromASTE_HR_removeboundary_v2_capped.bin', 4.185),
    'S': ('S_wt_fromASTE_HR_removeboundary_v2.bin', 'S_wt_fromASTE_HR_removeboundary_v2_capped.bin', 1.70),
}

wet = rdmds(DIRROOT + 'grid_hires_cleanbathy/hFacC') > 0
NZ, NY, NX = wet.shape

for field, (fin, fout, cap) in FIELDS.items():
    w = np.fromfile(os.path.join(W_DIR, fin), '>f8')
    assert w.size == NZ * NY * NX, (fin, w.size)
    w = w.reshape(NZ, NY, NX)
    wmin = 1.0 / cap**2                       # sigma <= cap  <=>  w >= 1/cap^2
    hit = (w > 0) & (w < wmin)
    sig_old = 1 / np.sqrt(w[hit])
    out = np.where(hit, wmin, w)
    fn = os.path.join(W_DIR, fout)
    if os.path.exists(fn) and '--force' not in sys.argv:
        raise SystemExit(f'{fn} exists; pass --force to overwrite')
    out.astype('>f8').tofile(fn)
    ks = np.unique(np.nonzero(hit)[0])
    print(f'{field}: cap sigma <= {cap} -> {hit.sum()} cells changed '
          f'({(hit & wet).sum()} wet), levels {ks.tolist()}, old sigma there '
          f'{sig_old.min():.2f}..{sig_old.max():.2f} (median {np.median(sig_old):.2f})')
    assert ((out != w) == hit).all()
    print(f'   wrote {fn}')
