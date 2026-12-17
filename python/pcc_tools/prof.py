import sys; sys.argv,a=[sys.argv[0]],sys.argv[1:]
exec(open(__file__.replace('prof','deep')).read().split("c=np.sin")[0])
c=np.sin(np.radians(np.arange(181)))[:,None]
S=[load(p) for p in a]; W=S[0][2]; fl=np.where(W.any(0),W.argmax(0),99); D=(fl<15)&(np.abs(np.arange(181)-90)[:,None]<75); w0=(D*c)/(D*c).sum()
print('rms speed by level, columns with floor below level 15; n=%d;'%D.sum(),[p.split('output_')[1].split('/')[0]+p.split('_')[-1][:-4] for p in a])
for i in (39,37,34,31,28,25,22,20,18,16,15): print(i,' '.join('%6.2f'%np.sqrt(((v[i]**2+w[i]**2)*w0).sum()) for v,w,_ in S),'| mean-removed corr with last:',' '.join('%.2f'%(((w[i]*S[-1][1][i])*w0).sum()/np.sqrt((w[i]**2*w0).sum()*(S[-1][1][i]**2*w0).sum())) for v,w,_ in S))
