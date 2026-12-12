#!/usr/bin/env python3
# 2026-12-12 thcprofile.py <tag> [<tag> ...]: rms horizontal current speed [cm/s] by depth band at every kept
# deep-ocean restart (output_<tag>/hyd_restart_0Ma_<iter>.bin). Restart layout (FileIO_Hyd.cpp save_state):
# int32 header x5, then t, u, v, w, ... each im*jm*km doubles; velocities non-dimensional, x u_0 = 0.24 m/s.
# Depth of level i = (rad.z[im-1] - rad.z[i]) * L_hyd with the sinh stretch beta = 2 (cHydrosphereModel.cpp).
# Water = cells whose speed is non-zero in the file (land carries exactly 0).
import sys, glob, re, numpy as np
im, jm, km, u0, L, beta = 41, 181, 361, 0.24, 6000.0, 2.0
xi = np.linspace(0, 1, im)                                   # rad.z - 1, bottom (0) to top (1)
r  = 1 - np.sinh(beta * (1 - xi)) / np.sinh(beta)            # sinh-stretched, fine at the top
depth = (r[-1] - r) * L
bands = [(0, 200), (200, 1000), (1000, 3000), (3000, 6001)]
lat = 90 - np.arange(jm)
wt = np.cos(np.radians(lat))[None, :, None]
def load(f):
    n = im * jm * km
    a = np.fromfile(f, dtype=np.float64, offset=20, count=4 * n).reshape(4, im, jm, km)
    return a[2] * u0, a[3] * u0, a[1] * u0                   # v, w, u_radial [m/s]
for tag in sys.argv[1:]:
    files = sorted(glob.glob(f'output_{tag}/hyd_restart_0Ma_*.bin'), key=lambda f: int(re.findall(r'_(\d+)\.bin', f)[0]))
    print(f'== {tag}   rms horizontal speed [cm/s] by depth band, cos-lat weighted;  rms / max radial u [mm/s]')
    print('   iter' + ''.join(f'  {a:>5d}-{b:<5d}m' for a, b in bands) + '    radial rms / max')
    for f in files:
        it = int(re.findall(r'_(\d+)\.bin', f)[0])
        v, w, u = load(f)
        s2 = v * v + w * w
        water = s2 > 0
        row = []
        for a, b in bands:
            m = water & ((depth >= a) & (depth < b))[:, None, None]
            ww = np.broadcast_to(wt, m.shape)[m]
            row.append(100 * np.sqrt((s2[m] * ww).sum() / ww.sum()) if ww.sum() > 0 else float('nan'))
        uu = u[water]
        print(f'   {it:4d}' + ''.join(f'  {x:11.3f}' for x in row) + f'    {1e3*np.sqrt((uu**2).mean()):.3f} / {1e3*np.abs(uu).max():.2f}')
