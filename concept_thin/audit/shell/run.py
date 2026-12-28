import sys; from ms import *; import os
h=float(sys.argv[1]); x0=float(sys.argv[2]) if len(sys.argv)>2 else -37.2; opt=sys.argv[3:]; t0=time.time(); f=f'g_{h:g}_{x0:g}.npz'
if not os.path.exists(f): V,Q,th,tc,N=mesh(h,x0); np.savez(f,V=V,Q=Q,th=th,tc=tc,N=N)
z=np.load(f); V,Q,th,tc,N=(z[k] for k in('V','Q','th','tc','N'))
if 'mean' in opt: th=tc
if 'g93' in opt: th=th*.91
S=Sh(V,Q,th); print('h',h,'x0',x0,opt,len(V),'nodes',len(Q),'quads th',np.percentile(th,[1,10,50,90]).round(2),f'{time.time()-t0:.0f} s',flush=True)
c=V[Q].mean(1); g=N[Q].mean(1); sg=np.sign((S.n*g).sum(1))[:,None]*S.n
keel=(np.abs(np.abs(V[:,1])-YP)<max(1.6,h*.55))&(V[:,2]<66)&(V[:,0]<334); rib=(np.abs(V[:,1])>102.5)&(V[:,0]>194)&(V[:,0]<298); fix=keel|rib
tail=(V[:,0]>373)&(np.abs(V[:,1])<40)&~fix; sc=np.array(SC); tie=np.flatnonzero((np.hypot(V[:,None,0]-sc[None,:,0],V[:,None,1]-sc[None,:,1])<7).any(1)&(V[:,2]>66)&~fix)
if x0>0: fix|=V[:,0]<x0+.1
def fs(rx,t):
    a=keel|(rib&(V[:,0]<rx))
    if x0>0: a=a|(V[:,0]<x0+.1)
    o=np.r_[(6*np.flatnonzero(a)[:,None]+np.arange(3)).ravel(),(6*np.flatnonzero(tail)[:,None]+[1,2]).ravel()]
    return np.r_[o,6*tie+1] if t else o
print('fixed',keel.sum(),rib.sum(),'tail',tail.sum(),'tie',len(tie))
fin=[(254,79),(254,84),(254,-84),(272,67),(177,94),(190,-94),(98,94),(130,94)]
spot=(np.abs(c[:,0]-259)<9)&(np.abs(np.abs(c[:,1])-85)<10)&(c[:,2]>75)
def rep(nm,U,x=None):
    f=S.st(U); p=pr(f); i=f[...,0].max(1); m=c[:,0]>x0+12; o=[]
    for lab,v,l in(('pull',p,20.),('layer',i,11.4)):
        for b,q in(('B1',c[:,0]<150),('B2',c[:,0]>=150)):
            if (q&m).any(): k=np.argmax(v*(q&m)); o.append(f'{b} {lab} {v[k]:.2f} SF {l/v[k]:.2f} {c[k].round(0).astype(int).tolist()} t{th[k]:.2f}')
    if spot.any(): o.append(f'SPOT pull {p[spot].max():.2f} layer {i[spot].max():.2f}')
    b=(f[:,0]-f[:,1])/2; m_=S.mem; o.append(f'min membrane {m_[:,:2].min():.2f}')
    print(nm,'move',round(float(np.linalg.norm(U.reshape(-1,6)[:,:3],axis=1).max()),2),'|',' | '.join(o),f'{time.time()-t0:.0f}s',flush=True)
q0=.5*1.225*(100/3.6)**2*1e-6; P=np.zeros((len(V),6)); [np.add.at(P[:,:3],Q[:,a],sg*S.A[:,None]*q0/4) for a in range(4)]
Tz=np.zeros_like(P); Tz[tie,2]=1/len(tie)
gz=np.zeros_like(P); [np.add.at(gz[:,2],Q[:,a],-S.A*tc*1.24e-6*9.81*7.5/4) for a in range(4)]
for nm,rx,t in (('as skin_fe: rib to 298, side hold',298,1),('rib to 274, side hold',274.5,1),('rib to 274, no side hold',274.5,0),('no rib hold, side hold',0,1)):
    S.fac(fs(rx,t)); print('--',nm); U=S.lu.solve((P+17*Tz).ravel()); rep('suck Cp1 +17N',U)
    if 'buck' in opt:
        for sg_ in(1,-1):
            w,m=S.buck(sg_*U); print('   buckling',sg_,w,[V[np.linalg.norm(m[:,k].reshape(-1,6)[:,:3],axis=1).argmax()].round(0).tolist() for k in range(4)])
    rep('press Cp1 -17N',-U); rep('suck Cp1 +45N on covers',S.lu.solve((P+45*Tz).ravel()))
    if rx==274.5:
        rep('landing self 7.5g',S.lu.solve(gz.ravel())); rn=np.flatnonzero(rib&(V[:,0]<rx)); f=np.zeros_like(P); f[rn,2]=1e5*.6; rep('landing: rib moves +-0.6 mm with the spar',S.lu.solve(f.ravel()))
        for x,y in fin:
            k=np.flatnonzero((np.hypot(V[:,0]-x,V[:,1]-y)<7)&(V[:,2]>66))
            if len(k): f=np.zeros_like(P); f[k,2]=-10/len(k); rep(f'10 N down at {x},{y}',S.lu.solve(f.ravel()))
