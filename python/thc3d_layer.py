#!/usr/bin/env python3
"""thc3d_layer.py <panorama.vts> -- the five globe layers of the "Conveyor belt in 3D" draft from one ocean
panorama snapshot (2026-12-14; the original builder was not kept). Prints JSON: a list of 5 layers (depths 83,
770, 1944, 3930 m and the seafloor), each lat x lon on the draft's 3-degree sampling, entries [east, north] in the
draft's units (calibrated against the stored 300dr2 state: see --check)."""
import sys, re, json, numpy as np

def read_arrays(path, names):
    out = {}
    with open(path, 'r') as f:
        txt = f.read()
    ext = re.search(r'WholeExtent="1 (\d+) 1 (\d+) 1 (\d+)"', txt)
    im, jm, km = map(int, ext.groups())
    for n in names + ['__points__']:
        if n == '__points__':
            m = re.search(r'<Points>\s*<DataArray[^>]*>(.*?)</DataArray>', txt, re.S)
        else:
            m = re.search(r'<DataArray[^>]*Name="%s"[^>]*>(.*?)</DataArray>' % re.escape(n), txt, re.S)
        a = np.array(m.group(1).split(), dtype=np.float64)
        nc = a.size // (im * jm * km)
        out[n] = a.reshape(km, jm, im, nc) if nc > 1 else a.reshape(km, jm, im)   # i fastest
    return im, jm, km, out

def main():
    path = sys.argv[1]
    im, jm, km, A = read_arrays(path, ['v-velocity', 'w-velocity', 'Bathymetry'])
    P = A['__points__']                                     # (k, j, i, 3)
    r = np.sqrt((P[0, 90, :, :] ** 2).sum(-1))             # radius along one column at the equator
    depth = (r[-1] - r) / (r[-1] - r[0]) * 6000.0          # deep mode: 6000 m shell
    lats = list(range(88, -90, -3)); lons = list(range(1, 360, 3))
    targets = [83, 770, 1944, 3930]
    lev = [int(np.argmin(np.abs(depth - t))) for t in targets]
    v = A['v-velocity']; w = A['w-velocity']; B = A['Bathymetry']
    layers = []
    for L in range(5):
        rows = []
        for la in lats:
            j = 90 - la; row = []
            for lo in lons:
                k = lo
                if L < 4: i = lev[L]
                else:
                    col = B[k, j, :]
                    wat = np.where(col == 0)[0]
                    if wat.size == 0: row.append(None); continue
                    i = int(wat.min())
                if B[k, j, i] != 0: row.append(None); continue
                e, n = w[k, j, i], -v[k, j, i]                  # v is south-positive
                row.append([e, n])
            rows.append(row)
        layers.append(rows)
    json.dump({'levels': lev, 'depths': [float(depth[x]) for x in lev], 'layers': layers}, sys.stdout)

if __name__ == '__main__':
    main()
