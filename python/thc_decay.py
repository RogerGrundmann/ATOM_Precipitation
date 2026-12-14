#!/usr/bin/env python3
"""thc_decay.py <outdir> [...] -- regional peak speeds of the conveyor IC per panorama snapshot, as % of the prescribed
field (thc_ic_prescribed.bin, HYD_THC_IC_DUMP=1). Regions and depths as in the 3D draft (2026-12-14)."""
import sys, re, glob, numpy as np
REG=[('Undercurrent 140W',166,(-1,1),(219,221),'E'),('Gulf Stream',83,(28,40),(276,300),None),('Kuroshio',83,(25,36),(120,145),None),
     ('Agulhas',83,(-38,-28),(25,40),None),('ITF',166,(-10,3),(115,125),None),('Drake ACC',83,(-62,-55),(290,300),None),
     ('NADW',1944,(20,50),(285,330),None),('AABW Pac',None,(-40,-10),(180,200),None)]
def ic(d):
    f=open(d+'/thc_ic_prescribed.bin','rb'); im,jm,km=np.frombuffer(f.read(12),np.int32); z=np.frombuffer(f.read(8*im),np.float64)
    a=np.frombuffer(f.read(),np.float32).reshape(3,im,jm,km); return z,a[0],a[2],a[1]   # land, east, north
def pano(fn,im,jm,km):
    t=open(fn).read()
    def g(n):
        m=re.search(r'<DataArray[^>]*Name="%s"[^>]*>(.*?)</DataArray>'%n,t,re.S); return np.array(m.group(1).split(),float).reshape(km,jm,im).transpose(2,1,0)
    return g('w-velocity')/100, -g('v-velocity')/100
def peak(z,land,E,N,r):
    name,dep,(la0,la1),(lo0,lo1),cp=r; m=0
    for j in range(90-la1,90-la0+1):
        for k in range(lo0,lo1+1):
            col=np.where(land[:,j,k]==0)[0]
            if not col.size: continue
            i=col.min() if dep is None else int(np.argmin(np.abs(z-dep)))
            if land[i,j,k]!=0: continue
            v=E[i,j,k] if cp=='E' else np.hypot(E[i,j,k],N[i,j,k]); m=max(m,v)
    return m
for d in sys.argv[1:]:
    z,land,E0,N0=ic(d); im,jm,km=land.shape; p0=[peak(z,land,E0,N0,r) for r in REG]
    fs=sorted(glob.glob(d+'/*panorama_*.vts'),key=lambda f:int(re.search(r'_(\d+)\.vts',f).group(1)))
    print('==',d,' prescribed cm/s:',' '.join('%s %.0f'%(r[0],100*p) for r,p in zip(REG,p0)))
    print('%5s '%'iter'+' '.join('%11s'%r[0][:11] for r in REG))
    for f in fs:
        E,N=pano(f,im,jm,km); it=int(re.search(r'_(\d+)\.vts',f).group(1))
        print('%5d '%it+' '.join('%10.0f%%'%(100*peak(z,land,E,N,r)/p) for r,p in zip(REG,p0)))
