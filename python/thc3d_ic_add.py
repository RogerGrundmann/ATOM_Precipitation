#!/usr/bin/env python3
"""thc3d_ic_add.py <data.json> <key> <label> <panorama.vts> -- add one panorama snapshot as a state of the
"Conveyor belt initial condition in 3D" draft (2026-12-14). Same layers and sampling as thc3d_ic_data.py: the level
nearest each stored depth, the lowest water level for the seafloor layer, the strongest of the four 1-degree vectors in
each 2-degree cell, [east, north] in mm/s. Land = the panorama's Bathymetry flag. Rewrites <data.json> in place."""
import sys, re, json, numpy as np
fn, key, label, pano = sys.argv[1:5]
D = json.load(open(fn))
txt = open(pano).read()
im, jm, km = map(int, re.search(r'WholeExtent="1 (\d+) 1 (\d+) 1 (\d+)"', txt).groups())
def arr(n):
    m = re.search(r'<DataArray[^>]*Name="%s"[^>]*>(.*?)</DataArray>' % n, txt, re.S)
    return np.array(m.group(1).split(), np.float64).reshape(km, jm, im).transpose(2, 1, 0)   # -> (i, j, k)
E = arr('w-velocity') / 100.0; N = -arr('v-velocity') / 100.0; land = arr('Bathymetry')   # cm/s -> m/s; v south-positive
lev = D['levels']
floor = np.full((jm, km), -1)
for j in range(jm):
    for k in range(km):
        w = np.where(land[:, j, k] == 0)[0]
        if w.size: floor[j, k] = w.min()
layers = []
for L in range(len(D['depths'])):
    res = []
    for la in D['lat']:
        j = 90 - la
        for lo in D['lon']:
            best = None
            for jj in (j, min(j + 1, jm - 1)):
                for kk in (lo, (lo + 1) % (km - 1)):
                    i = lev[L] if L < len(lev) else floor[jj, kk]
                    if i < 0 or land[i, jj, kk] != 0: continue
                    e, n = E[i, jj, kk], N[i, jj, kk]
                    if best is None or e*e + n*n > best[0]**2 + best[1]**2: best = (e, n)
            res.append(None if best is None else [int(round(best[0] * 1000)), int(round(best[1] * 1000))])
    layers.append(res)
D['states'][key] = layers
D.setdefault('labels', {})[key] = label
json.dump(D, open(fn, 'w'), separators=(',', ':'))
print('added', key, label)
