#!/usr/bin/env python3
"""
Widen the frozen boundary band of the HR T/S initial-condition prior from 4 to
12 HR cells (1 -> 3 LR), so it matches the atmospheric gentim2d weights
(xx_weights_v2.py: BND_HR = 12, w[:12,:] *= 1e5, w[12:,-12:] *= 1e5).  The
inputs are left untouched; run make_lr_weights_from_hr.py afterwards so the LR
files inherit the band (3 LR cells, no separate LR band).

    python widen_ts_band_hr.py [--force]

Why 12 and not 4: the domain's south and east edges are closed walls through
open ocean.  tempAdvScheme = 30 (DST3) and the biharmonic viscosity reach +-2
cells, and in the multi-grid run the gradient comes from the LR adjoint, so a
1-LR-cell band leaves free LR cells whose stencils touch the wall.  In the 10-day
_capped runs the T adjustment next to the 1-cell band at the east wall was 3.9x
(MG) the level 8-15 LR cells in.  12 HR is also a multiple of MSfacX = 4, so the
band restricts to whole LR cells.

The existing 4-cell band already carries the x1e5, so only the new cells
(12-cell band minus 4-cell band) are multiplied, and the result is checked to be
"capped prior x 1e5 everywhere in the 12-cell band".

Changing the weights reinterprets the control vector (penalty is sum(v^2)):
start the optimization from iteration 0 with coldstart, not by continuing one
run under different weights.
"""
import os
import sys

import numpy as np
from machine_config import ROOTDIR, DIRROOT, add_mitgcmutils
add_mitgcmutils()
from MITgcmutils import rdmds

W_DIR = os.path.join(ROOTDIR, 'input_weights_hires')
OLD_BND, NEW_BND, BOOST = 4, 12, 1e5
FIELDS = {   # field: (input, output)
    'T': ('T_wt_fromASTE_HR_removeboundary_v2_capped.bin', 'T_wt_fromASTE_HR_removeboundary_v2_capped_bnd12.bin'),
    'S': ('S_wt_fromASTE_HR_removeboundary_v2_capped.bin', 'S_wt_fromASTE_HR_removeboundary_v2_capped_bnd12.bin'),
}

wet = rdmds(DIRROOT + 'grid_hires_cleanbathy/hFacC') > 0
NZ, NY, NX = wet.shape


def band(b):
    m = np.zeros((NY, NX), bool)
    m[:b, :] = True
    m[:, NX - b:] = True
    return m


old, new = band(OLD_BND), band(NEW_BND)
add = new & ~old

for field, (fin, fout) in FIELDS.items():
    w = np.fromfile(os.path.join(W_DIR, fin), '>f8')
    assert w.size == NZ * NY * NX, (fin, w.size)
    w = w.reshape(NZ, NY, NX)

    # the old band must already be boosted: compare with the first interior ring
    ring = band(OLD_BND + 1) & ~old
    ratio = np.median(w[:, old][wet[:, old] & (w[:, old] > 0)]) / np.median(w[:, ring][wet[:, ring] & (w[:, ring] > 0)])
    assert ratio > 1e3, f'{fin}: 4-cell band does not look boosted (median ratio {ratio:.3g})'

    out = w.copy()
    out[:, add] *= BOOST
    fn = os.path.join(W_DIR, fout)
    if os.path.exists(fn) and '--force' not in sys.argv:
        raise SystemExit(f'{fn} exists; pass --force to overwrite')
    out.astype('>f8').tofile(fn)

    assert np.array_equal(out[:, ~new], w[:, ~new])           # interior untouched
    assert np.array_equal(out[:, old], w[:, old])             # old band untouched
    n = (wet[:, add] & (w[:, add] > 0)).sum()
    sig_in = 1 / np.sqrt(w[:, add][wet[:, add] & (w[:, add] > 0)])
    print(f'{field}: boosted {n} wet cells (HR rows {OLD_BND}-{NEW_BND - 1}, cols {NX - NEW_BND}-{NX - OLD_BND - 1}); '
          f'sigma there {np.median(sig_in):.3g} -> {np.median(sig_in) / np.sqrt(BOOST):.3g} (median)')
    print(f'   wrote {fn}')
