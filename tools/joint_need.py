import numpy as np,os,sys
W=os.environ['FEA_WORK']
for n,y in (('e23a','369.3'),('e12d','193.5')):
    z=np.load(W+f'/edge_{n}.npz',allow_pickle=True); e=z['e_'+y]; N=z['n_'+y]; x,zz=e.T
    b=np.round(x/4).astype(int); hi={k:zz[b==k].max() for k in set(b)}; lo={k:zz[(b==k)&(zz>62)].min() if ((b==k)&(zz>62)).any() else 1e9 for k in set(b)}
    top=np.array([hi[k]-q<q-lo[k] for k,q in zip(b,zz)]); inn=zz<62
    Z={'윗면':top&~inn,'아랫면 허브 앞':~top&~inn&(x<149),'아랫면 허브 자리':~top&~inn&(x>=149)&(x<=316),'아랫면 허브 뒤':~top&~inn&(x>316),'z<62':inn}
    print(n,{k:int(m.sum()) for k,m in Z.items()})
    for i,a in enumerate(z['names']):
        print(' ',a)
        for k,m in Z.items():
            if m.sum(): t=np.maximum(N[i][m][:,0],0); q=abs(N[i][m][:,1]); r=np.hypot(t,q); j=r.argmax(); print(f'      {k}: {r[j]:.2f} (당김 {t[j]:.2f} 전단 {q[j]:.2f} x {x[m][j]:.0f} z {zz[m][j]:.0f}) 평균당김 {t.mean():.2f} 전단 {q.mean():.2f}')
