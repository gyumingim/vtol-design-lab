# auditor's quasi-static envelope of one leg: feet H = mu N; axial leg force = spring(s) +- bushing binding; stop fuse = crush can 150 N +20 %
import numpy as np
for nm,C,F in(('front',(70,189,34),(55,205,-232)),('rear',(308,189,45),(365,205,-232))):
    C,F=np.array(C,float),np.array(F,float); L=np.linalg.norm(F-C); u=(F-C)/L; best={}
    for mub in(.05,.1,.15):
      for mu in(0,.4,.6):
        for s in np.r_[np.arange(0,63.1,1),63.0]:
          top=[94*1.1,180.] if s>=63 else [ (18+1.2*s)*1.1 ]
          for sp in top:
            for name,d in dict(aft=(1,0),fwd=(-1,0),out=(0,1),inn=(0,-1)).items():
              ft=F-u*s; ou=max(95-s,5); lap=(67 if nm=='front' else 83.5)+s; k=1+2*ou/lap
              # foot force f=(mu N d, N); axial comp A=f.(-u); lateral Lp; A = sp+5+mub*k*Lp (compressing)
              N=sp
              for _ in range(200):
                  f=np.array([mu*N*d[0],mu*N*d[1],N]); A=-f@u; Lp=np.linalg.norm(f+A*u); N*=((sp+5+mub*k*Lp)/A)**.7 if A>0 else 1
              f=np.array([mu*N*d[0],mu*N*d[1],N]); me=np.linalg.norm(np.cross(ft-(C+13*u),f))/1e3; ins=np.array([C[0],97.,C[2]]); mb=np.cross(ft-ins,f)/1e3; b=np.hypot(mb[0],mb[2]); t=abs(mb[1])
              for q,v in dict(elbow=me,bar_bend=b,bar_tors=t,N=N,H=mu*N).items():
                  if v>best.get((mub,q),(0,))[0]: best[mub,q]=(round(float(v),1),name if mu else 'vertical',f'mu{mu} s{s:.0f} N{N:.0f}')
    print(nm); [print('  ',k,v) for k,v in best.items()]
    for nme,f in dict(vert134=(0,0,134),vert180=(0,0,180),aft=(77,0,134),fwd=(-77,0,134),side=(0,77,134),side_in=(0,-77,134),s54=(0,54,89),s54in=(0,-54,89)).items():
        f=np.array(f,float); M=np.cross(F-(C+13*u),f)/1e3; B=np.cross(F-np.array([C[0],97,C[2]]),f)/1e3; B5=np.cross(F-np.array([C[0],50,C[2]]),f)/1e3; print('   straight leg',nme,'elbow',round(np.linalg.norm(M),1),'bar at saddle edge bend',round(np.hypot(B[0],B[2]),1),'at y50',round(np.hypot(B5[0],B5[2]),1),'tors',round(abs(B[1]),1),'bolt one-leg',round(abs(B[1])*1e3/160+abs(np.cross(F-np.array([C[0],0,C[2]]),f)[0])/164-f[2]/4),'two-leg',round(2*abs(B[1])*1e3/160-f[2]/2))
