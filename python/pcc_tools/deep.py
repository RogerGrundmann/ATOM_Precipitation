import re,sys,numpy as np
def load(p):
    t=open(p).read(); im,jm,km=map(int,re.search(r'WholeExtent="1 (\d+) 1 (\d+) 1 (\d+)"',t).groups())
    f=lambda n:np.array(re.search(r'<DataArray[^>]*Name="%s"[^>]*>(.*?)</DataArray>'%n,t,re.S).group(1).split(),np.float64).reshape(km,jm,im).transpose(2,1,0)[:,:,:360]
    return f('v-velocity'),f('w-velocity'),f('Bathymetry')==0
c=np.sin(np.radians(np.arange(181)))[None,:,None]; lat=90-np.arange(181)
L=[('80-55S',-80,-55),('55-35S',-55,-35),('35S-35N',-35,35),('35-65N',35,65),('65-90N',65,90)]
print('levels 0-19 (below 3 km): sum of speed^2 by latitude band, and mean(depth-mean)/deviation split, arbitrary units')
for p in sys.argv[1:]:
    v,w,W=load(p); I=np.arange(W.shape[0])[:,None,None]; D=W&(I<20); n=W.sum(0).clip(1)
    vm=(v*W).sum(0)/n; wm=(w*W).sum(0)/n
    e=(v*v+w*w)*D*c; em=((vm**2+wm**2)[None]*D*c).sum(); ed=(((v-vm)**2+(w-wm)**2)*D*c).sum(); N=(D*c).sum()
    print(p.split('output_')[1].split('/')[0],p.split('_')[-1][:-4],'total %.2f mean %.2f dev %.2f |'%(e.sum()/N,em/N,ed/N),' '.join('%s %.2f'%(q,e[:,(lat>=a)&(lat<b)].sum()/N) for q,a,b in L))
