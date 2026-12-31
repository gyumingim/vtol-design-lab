import sys; NN=sys.argv[1:]; sys.argv=sys.argv[:1]
import gfe as g,numpy as np,os
for n in NN:
    Z=np.load(f'n04/_k_{n}.npz'); D=Z['D'].transpose(2,0,1); lo=Z['lo'][[2,0,1]].astype(float); X=[lo[i]+(np.arange(D.shape[i])+.5)*.2 for i in range(3)]; s,x,y=np.meshgrid(*X,indexing='ij'); zh=lo[0]+9.; zh=float(Z['zh']) if 'zh' in Z else zh
    f=(lambda q:4.40-.0925*q+.0005*q*q) if n[0]=='D' else (lambda q:5.40-.042*q)
    fix=np.zeros(D.shape,bool); fix[[0,-1]]=1; far=np.zeros(D.shape,bool); far[9:-9]=1; O0=D>.45; H={}
    for nm,(hx,w) in dict(front=(5.5,3.1),rear=(15.2,2.2)).items(): r=np.hypot(x-hx,s-zh-w); H[nm]=(hx,r,f(hx)-y)
    O=O0.copy()
    for hx,r,d in H.values(): O&=~((r<.8)&(d<5))
    for nm,(hx,r,d) in H.items():
        an=O0&(r>.8)&(r<1.25); th=O&(r>=.8)&(r<1.15)&(d>.2)&(d<4.2); full=((r>=.8)&(r<1.15)&(d>.2)&(d<4.2)).sum(); print(n,nm,'thread zone filled %.0f %%'%(100*th.sum()/full),'side cells',end=' ',flush=True)
        P=g.solve(O,fix,th,(0,0,38.)); R={}
        for sg in(1,-1):
            wl=O&(r>=.8)&(r<1.15)&(d>0)&(d<2.)&((x-hx)*sg>.5*r); R[sg]=g.solve(O,fix,wl,(0,16.*sg,0)); print(wl.sum(),end=' ')
        print()
        g.rep(' pull 38 only',P[0],P[1],P[2],P[3],P[4],lo,far)
        for sg in(1,-1):
            B=R[sg]; print('  stiffness side',round(16/B[4])); g.rep(f' DIRECT pull 27 + side 16 {"aft" if sg>0 else "fwd"}',B[0],P[1]*27/38+B[1],B[2],B[3],B[4],lo,far); g.rep(f' pull 38 + side 16 {"aft" if sg>0 else "fwd"}',B[0],P[1]+B[1],B[2],B[3],B[4],lo,far); g.rep(f' pull 38 + side 32',B[0],P[1]+2*B[1],B[2],B[3],B[4],lo,far)
