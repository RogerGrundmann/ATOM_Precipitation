import re,sys,numpy as np
def load(p):
    t=open(p).read(); im,jm,km=map(int,re.search(r'WholeExtent="1 (\d+) 1 (\d+) 1 (\d+)"',t).groups())
    f=lambda n:np.array(re.search(r'<DataArray[^>]*Name="%s"[^>]*>(.*?)</DataArray>'%n,t,re.S).group(1).split(),np.float64).reshape(km,jm,im).transpose(2,1,0)[:,:,:360]
    return f('v-velocity'),f('w-velocity'),f('Bathymetry')==0
S=[load(p) for p in sys.argv[1:]]; W=S[0][2]; im=W.shape[0]
c=np.sin(np.radians(np.arange(181)))[None,:,None]
fl=np.where(W.any(0),W.argmax(0),99); I=np.arange(im)[:,None,None]
ab=I-fl[None]                       # levels above the seafloor
deep=fl<25
bands={'floor cell':(ab==0)&deep,'1-2 above':(ab>0)&(ab<3)&deep,'3-5 above':(ab>2)&(ab<6)&deep,'rest':(ab>5)&deep&(I<38)}
def m1(a,ax):  # half amplitude of the 2-cell zigzag
    return 0.25*(2*a-np.roll(a,1,ax)-np.roll(a,-1,ax))
for n,b in bands.items():
    for tag,(v,w,_) in zip(sys.argv[1:],S):
        wt=(b&W)*c; r=lambda q:np.sqrt((q*q*wt).sum()/wt.sum())
        ok=W&np.roll(W,1,1)&np.roll(W,-1,1)&np.roll(W,1,2)&np.roll(W,-1,2)
        wo=(b&ok)*c; ro=lambda q:np.sqrt((q*q*wo).sum()/wo.sum())
        nb=b&W&~ok; wn=nb*c; rn=lambda q:np.sqrt((q*q*wn).sum()/wn.sum())
        print('%-11s %-34s v %.2f w %.2f | open cells v %.2f w %.2f zigzag: v-lat %.2f w-lon %.2f v-lon %.2f w-lat %.2f | beside land v %.2f w %.2f (%d%%)'%(n,tag.split('output_')[1].replace('0Ma_smooth_Hyd_panorama_',''),r(v),r(w),ro(v),ro(w),ro(m1(v,1)),ro(m1(w,2)),ro(m1(v,2)),ro(m1(w,1)),rn(v),rn(w),100*nb.sum()/(b&W).sum()))
v,w,_=S[-1]; sp=np.hypot(v,w)*W
for q in np.argsort(sp.ravel())[::-1][:6]:
    i,j,k=np.unravel_index(q,sp.shape); print('fastest',i,90-j,k,'%.1f'%sp[i,j,k],'above floor',ab[i,j,k])
print('--- blocked cells (land on both sides along the component)')
wv=W&~np.roll(W,1,1)&~np.roll(W,-1,1); ww=W&~np.roll(W,1,2)&~np.roll(W,-1,2)
for tag,(v,w,_) in zip(sys.argv[1:],S):
    e=((v**2+w**2)*W*c).sum(); ev=(v**2*wv*c).sum(); ew=(w**2*ww*c).sum()
    d=deep&(ab<3); eb=((v**2+w**2)*(W&d)*c).sum(); evb=((v**2*wv+w**2*ww)*d*c).sum()
    print(tag.split('output_')[1],'cells v %d w %d  rms v %.2f w %.2f  max %.1f %.1f | share of sum speed^2: all %.1f%%, lowest 3 deep levels %.1f%%'%(wv.sum(),ww.sum(),np.sqrt(ev/(wv*c).sum()),np.sqrt(ew/(ww*c).sum()),abs(v*wv).max(),abs(w*ww).max(),100*(ev+ew)/e,100*evb/eb))
for q in np.argsort(sp.ravel())[::-1][:12]:
    i,j,k=np.unravel_index(q,sp.shape); print('lev',i,'lat',90-j,'lon',k,'now v %.1f w %.1f'%(v[i,j,k],w[i,j,k]),'at100 v %.1f w %.1f'%(S[1][0][i,j,k],S[1][1][i,j,k]),'land N,S,W,E',*(int(not W[i,a,b%360]) for a,b in((j-1,k),(j+1,k),(j,k-1),(j,k+1))))
