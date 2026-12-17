import json,math,sys
D=json.load(open(sys.argv[1]));nl=len(D['lon'])
REG=[('Undercurrent 140W',0,0,0,218,222,'e'),('Gulf Stream',0,28,40,276,300,0),('Kuroshio',0,25,36,120,145,0),('Agulhas',0,-38,-28,25,40,0),('Indonesian Thr.',1,-10,3,115,125,0),('ACC Drake',0,-62,-55,290,300,0),('NADW 1944 m',3,20,50,285,330,0),('Bottom Pacific',5,-40,-10,180,200,0)]
def rm(s,r):
    A=D['states'][s][r[1]];m=0
    for a,la in enumerate(D['lat']):
        for b,lo in enumerate(D['lon']):
            v=A[a*nl+b]
            if v and r[2]<=la<=r[3] and r[4]<=lo<=r[5]: m=max(m,v[0] if r[6]=='e' else math.hypot(*v))
    return m/10
K=sys.argv[2:]
print('%-18s'%'cm/s'+''.join('%14s'%k for k in K))
for r in REG:
    p=rm(K[0],r);print('%-18s'%r[0]+''.join('%7.1f %4.0f%% '%(rm(k,r),100*rm(k,r)/p) for k in K))
for L in range(len(D['depths'])):
    o=[]
    for k in K:
        A=D['states'][k][L];s=q=n=0
        for a in range(1,len(D['lat'])-1):
            for b in range(nl):
                x=[A[a*nl+b],A[a*nl+(b+1)%nl],A[a*nl+(b-1)%nl],A[(a+1)*nl+b],A[(a-1)*nl+b]]
                if None in x: continue
                w=math.cos(math.radians(D['lat'][a]));n+=w
                for z in (0,1):
                    q+=w*x[0][z]**2; s+=w*(x[0][z]-sum(y[z] for y in x[1:])/4)**2
        o.append('%6.2f/%.2f'%(math.sqrt(q/n)/10,math.sqrt(s/q)))
    print('rms cm/s / roughness',D['depths'][L],'  '.join(o))
