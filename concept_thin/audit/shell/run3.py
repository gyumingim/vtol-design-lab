# body + covers CF, CR as separate shells joined only at the cover screws; suction (covers lift off the seat, so no contact needed) and pull on lids passed to the covers
import sys,os; from ms import *
h=float(sys.argv[1]); opt=sys.argv[2:]; fac=.91 if 'g' in opt else 1.; M=[]
for nm,pt,x0,x1 in (('b',('B1','B2'),-37.2,387.),('f',('CF',),-33.2,158.),('r',('CR',),150.4,335.8)):
    f=f'c_{nm}_{h:g}.npz'
    if not os.path.exists(f): V,Q,th,tc,N=mesh(h,x0,x1,pt); np.savez(f,V=V,Q=Q,th=th,tc=tc,N=N)
    z=np.load(f); M.append([z[k] for k in('V','Q','th','tc','N')])
o=np.cumsum([0]+[len(m[0]) for m in M]); V=np.concatenate([m[0] for m in M]); Q=np.concatenate([m[1]+a for m,a in zip(M,o)]); th=np.concatenate([m[2] for m in M])*fac; N=np.concatenate([m[4] for m in M]); part=np.repeat([0,1,2],[len(m[1]) for m in M]); np_=np.repeat([0,1,2],[len(m[0]) for m in M])
S=Sh(V,Q,th); c=V[Q].mean(1); g=N[Q].mean(1); sg=np.sign((S.n*g).sum(1))[:,None]*S.n; q1=.5*1.225*(100/3.6)**2*1e-6
A2=[(S.A*sg[:,2]*(part==k)).sum() for k in(1,2)]; print('h',h,opt,[len(m[0]) for m in M],'cover projected area mm2',np.round(A2),'lift at Cp1 N',np.round(np.array(A2)*q1,1),'thickness of covers med',[round(float(np.median(m[2])),2) for m in M])
sc=np.array(SC); rows=[]; tie_n=[]
up=V[:,2]>66
E_=[]; K=S.K.tolil() if False else S.K
I,J,W=[],[],[]; used=[]
for x,y in sc:
    d=np.hypot(V[:,0]-x,V[:,1]-y)
    def near(m): q=np.flatnonzero(m&up&(d<10)); return q[np.argsort(d[q])[:5]]
    b=near(np_==0); a=max((near(np_==k) for k in(1,2)),key=lambda q:(len(q)>0)*(20-d[q].mean() if len(q) else 0))
    if len(a)==0 or len(b)==0: print('screw without nodes',x,y,len(a),len(b)); continue
    used.append((len(b),len(a),round(float(d[b].max()),1),round(float(d[a].max()),1)))
    for i in a:      # each cover node held to mean of body nodes near screw (stiff), 3 translations
        for t in range(3):
            w=np.r_[1.,-np.ones(len(b))/len(b)]; ix=np.r_[6*i+t,6*b+t]; k=2e3/len(a)*np.outer(w,w); I.append(np.repeat(ix,len(ix))); J.append(np.tile(ix,len(ix))); W.append(k.ravel())
S.K=S.K+sp.csc_matrix((np.concatenate(W),(np.concatenate(I),np.concatenate(J))),S.K.shape); print('screws',len(used),used)
keel=(np_==0)&(np.abs(np.abs(V[:,1])-YP)<max(1.6,h*.55))&(V[:,2]<66)&(V[:,0]<334); rib=(np_==0)&(np.abs(V[:,1])>102.5)&(V[:,0]>194)&(V[:,0]<298); tail=(np_==0)&(V[:,0]>373)&(np.abs(V[:,1])<40)&~keel
F=np.zeros((len(V),6)); 
def press(cb,cc): 
    F=np.zeros((len(V),6)); q=q1*np.where(part==0,cb,cc); [np.add.at(F[:,:3],Q[:,a],sg*(S.A*q)[:,None]/4) for a in range(4)]
    def add(m,f): F[np.flatnonzero(m),2]+=f/max(m.sum(),1); assert m.sum(),f
    add((np_==1)&(np.hypot(V[:,0]+14,V[:,1])<12),q1*cc*178*58/2); add((np_==2)&(V[:,0]<154+h)&(np.abs(V[:,1])<30),q1*cc*178*58/2); bx=(np_==2)&(V[:,1]>-95)&(V[:,1]<-29)&(V[:,0]<219); add(bx,q1*cc*70*55*.9); return F
print('total up-force on covers with lids at Cp1',round(press(0,1.)[:,2].sum(),1),'N')
for nm,rx in(('rib z only',274.5),('rib from x200',274.5)):
    rr=rib&(V[:,0]<rx)&(V[:,0]>(200 if 'x200' in nm else 0)); S.fac(np.r_[(6*np.flatnonzero(keel)[:,None]+np.arange(3)).ravel(),(6*np.flatnonzero(rr)[:,None]+([2] if 'z only' in nm else [0,1,2])).ravel(),(6*np.flatnonzero(tail)[:,None]+[1,2]).ravel()])
    for cb,cc in((1,1),):
        U=S.lu.solve(press(cb,cc).ravel()); f=S.st(U); p=pr(f); i=f[...,0].max(1); W2=sp.csr_matrix; o=[]
        for b,m in(('B1',(part==0)&(c[:,0]<150)),('B2',(part==0)&(c[:,0]>=150)),('CF',part==1),('CR',part==2)):
            r=(np.hypot(c[:,None,0]-sc[None,:,0],c[:,None,1]-sc[None,:,1])<6.5).any(1)&(c[:,2]>66); m=m&~r
            for lab,v,l in(('pull',p,20.),('layer',i,11.4)): k=np.argmax(v*m); far=np.linalg.norm(c-c[k],axis=1)>25; k2=np.argmax(v*m*far); o.append(f'[2nd {v[k2]:.1f} {c[k2].round(0).astype(int).tolist()}] '+f'{b} {lab} {v[k]:.2f} SF {l/v[k]:.2f} {c[k].round(0).astype(int).tolist()} t{th[k]:.2f}')
        u=np.linalg.norm(U.reshape(-1,6)[:,:3],axis=1); print(nm,f'Cp body {cb} covers {cc}: move body {u[np_==0].max():.2f} covers {u[np_>0].max():.2f} |',' | '.join(o),flush=True)
