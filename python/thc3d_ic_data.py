#!/usr/bin/env python3
"""thc3d_ic_data.py <outdir> -- data for the 3D draft of the analytic conveyor-belt initial condition (2026-12-14).
Reads <outdir>/thc_ic_prescribed.bin (HYD_THC_IC_DUMP=1: before the initial projection) and
<outdir>/0Ma_smooth_Hyd_panorama_2.vts (after the projection, iteration 2). Writes JSON to stdout:
2-degree cells (the strongest of the four 1-degree vectors), six layers (five depths + the lowest water level), [east, north] in mm/s, null on land."""
import sys, re, json, numpy as np
out = sys.argv[1]
with open(out + '/thc_ic_prescribed.bin', 'rb') as f:
    im, jm, km = np.frombuffer(f.read(12), np.int32)
    z = np.frombuffer(f.read(8 * im), np.float64)
    a = np.frombuffer(f.read(), np.float32).reshape(3, im, jm, km)
land, vn_p, we_p = a[0], a[1], a[2]
txt = open(out + '/0Ma_smooth_Hyd_panorama_2.vts').read()
def arr(n):
    m = re.search(r'<DataArray[^>]*Name="%s"[^>]*>(.*?)</DataArray>' % n, txt, re.S)
    return np.array(m.group(1).split(), np.float64).reshape(km, jm, im).transpose(2, 1, 0)   # -> (i, j, k)
we_q = arr('w-velocity') / 100.0; vn_q = -arr('v-velocity') / 100.0          # cm/s, v south-positive -> m/s north
targets = [80, 200, 800, 2000, 4000]
lev = [int(np.argmin(np.abs(z - t))) for t in targets]
lats = list(range(88, -90, -2)); lons = list(range(0, 360, 2))
floor = np.full((jm, km), -1)
for j in range(jm):
    for k in range(km):
        wat = np.where(land[:, j, k] == 0)[0]
        if wat.size: floor[j, k] = wat.min()
def layer(E, Nn, L):
    res = []
    for la in lats:
        j = 90 - la
        for lo in lons:
            # the strongest of the four 1-degree vectors in this 2-degree cell, so narrow jets stay visible
            best = None
            for jj in (j, min(j + 1, jm - 1)):
                for kk in (lo, (lo + 1) % (km - 1)):
                    i = lev[L] if L < 5 else floor[jj, kk]
                    if i < 0 or land[i, jj, kk] != 0: continue
                    e, n = E[i, jj, kk], Nn[i, jj, kk]
                    if best is None or e*e + n*n > best[0]*best[0] + best[1]*best[1]: best = (e, n)
            res.append(None if best is None else [int(round(best[0] * 1000)), int(round(best[1] * 1000))])
    return res
D = {'depths': [round(float(z[x])) for x in lev] + ['seafloor'], 'lat': lats, 'lon': lons,
     'states': {'ic': [layer(we_p, vn_p, L) for L in range(6)], 'it2': [layer(we_q, vn_q, L) for L in range(6)]}}
# land mask at the surface for the globe
D['mask'] = [''.join('1' if land[im-1, 90-la, lo] != 0 else '0' for lo in lons) for la in lats]
json.dump(D, sys.stdout, separators=(',', ':'))
