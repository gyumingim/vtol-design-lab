# auditor's own landing simulation: rigid body 7.245 kg, 4 massless sliding legs, spring + stop + crush can + bushing binding, ground friction
import numpy as np,itertools
M=7.245; cg=np.array([.2265,0,.0627]); I=np.diag([.80,.85,1.55]); Ii=np.linalg.inv(I); g=9.81
Cb=np.array([[70,s*189,34] for s in(1,-1)]+[[308,s*189,45] for s in(1,-1)],float)/1e3; Ft=np.array([[55,s*205,-232] for s in(1,-1)]+[[365,s*205,-232] for s in(1,-1)],float)/1e3
L=np.linalg.norm(Ft-Cb,axis=1); u=(Ft-Cb)/L[:,None]; lap0=np.array([67,67,83.5,83.5])
def run(v,p,r,mu,vx,vy,mub=.15,ks=1.,fuse=150.,dt=1e-4,T=.16):
    p,r=np.radians(p),np.radians(r); R=np.array([[np.cos(p),0,np.sin(p)],[0,1,0],[-np.sin(p),0,np.cos(p)]])@np.array([[1,0,0],[0,np.cos(r),-np.sin(r)],[0,np.sin(r),np.cos(r)]])
    f0=Ft-cg; X=np.array([0,0,-(f0@R.T)[:,2].min()]); V=np.array([vx,vy,-v]); w=np.zeros(3); cr=np.zeros(4); o={k:0. for k in('elbow','bend97','bend50','tors','N','H','bolt','stroke','crush')}
    for it in range(int(T/dt)):
        um=u@R.T; f=f0@R.T; h=X[2]+f[:,2]; s=np.where(h<0,h/um[:,2],0.)*1e3; s=np.maximum(s,0)  # um_z<0
        F=np.zeros((4,3)); 
        for k in range(4):
            if s[k]<=0: continue
            a=f[k]-um[k]*s[k]/1e3; vf=V+np.cross(w,a); sd=-vf[2]/-um[k,2]*-1; sdot=-vf[2]/(-um[k,2]); vf=vf+0*um[k]; # slide speed of foot over ground (leg shortens along axis)
            vg=vf-um[k]*sdot; vh=vg[:2]; q=np.hypot(*vh); e=-vh/max(q,.02)
            sc=s[k]-cr[k]; sp=(18*min(sc/.5,1)+1.2*sc)*ks+300*max(sc-63,0) if sc>0 else 0
            if sp>fuse and cr[k]<12: cr[k]=min(12,s[k]-63-(fuse-93.6*ks)/300) ; sp=fuse
            kk=1+2*max(95-s[k],5)/(lap0[k]+s[k]); sg=np.tanh(sdot/.02); N=max(sp,0)
            d=np.array([mu*e[0],mu*e[1],1.]); A1=-(d@um[k]); Lp=np.linalg.norm(d+A1*um[k]); den=A1-sg*mub*kk*Lp; N=max((sp+5*sg)/max(den,.35),0) if sp>0 else 0
            F[k]=N*d; fb=R.T@F[k]; foot=(Ft[k]-u[k]*s[k]/1e3); me=np.linalg.norm(np.cross(foot-(Cb[k]+.013*u[k]),fb)); sy=np.sign(Cb[k,1]); 
            for y,nm in((.097,'bend97'),(.05,'bend50')): B=np.cross(foot-np.array([Cb[k,0],sy*y,Cb[k,2]]),fb); o[nm]=max(o[nm],np.hypot(B[0],B[2]))
            for nm,val in(('elbow',me),('tors',abs(B[1])),('N',N),('H',np.hypot(*F[k,:2])),('stroke',s[k]),('crush',cr[k])): o[nm]=max(o[nm],val)
        for i in(0,2):
            fb=F[i:i+2]@R; ft=Ft[i:i+2]-u[i:i+2]*s[i:i+2,None]/1e3; m=np.cross(ft-np.array([Cb[i,0],0,Cb[i,2]]),fb).sum(0); o['bolt']=max(o['bolt'],abs(m[1])/.160+abs(m[0])/.164-fb[:,2].sum()/4)
        a=f-um*s[:,None]/1e3; tq=np.cross(a,F).sum(0); Iw=R@Ii@R.T; w=w+dt*Iw@tq; V=V+dt*(F.sum(0)/M-[0,0,g]); X=X+dt*V; W=w*dt; S=np.array([[0,-W[2],W[1]],[W[2],0,-W[0]],[-W[1],W[0],0]]); R=R+S@R+.5*S@S@R
    return o
def table(v,name,tilts,mus,dirs,fuses=(120,180),speed=1.):
    b={}
    for (p,r),mu,(dx,dy),fu,ks in itertools.product(tilts,mus,dirs,fuses,(.9,1.1)):
        o=run(v,p,r,mu,dx*speed,dy*speed,fuse=fu,ks=ks)
        for k,q in o.items():
            if q>b.get(k,(0,))[0]: b[k]=(round(float(q),1),(p,r,mu,dx,dy,fu,ks))
    print(name,{k:q[0] for k,q in b.items()}); print('      at',{k:b[k][1] for k in('elbow','bend97','bolt','N')},flush=True)
import sys
T3=[(p,r) for p in(-3,0,3) for r in(-3,0,3)]; D=dict(aft=(1,0),fwd=(-1,0),right=(0,1),left=(0,-1))
if sys.argv[1]=='1':
    table(1.,'pure vertical, level',[(0,0)],(0.,),[(0,0)]); table(1.,'vertical, one leg / edge first 3 deg',T3[:],(0.,),[(0,0)])
    table(1.,'drag aft-moving mu .6, all tilts',T3,(.6,),[(1,0)]); table(1.,'drag fwd-moving mu .6',T3,(.6,),[(-1,0)])
else:
    table(1.,'side right mu .6',T3,(.6,),[(0,1)]); table(1.,'diagonal mu .6 (maker did not run)',T3,(.6,),[(.7,.7),(-.7,.7)]); table(1.,'one leg first 5/5 deg mu .6 (beyond the 3 deg case)',[(5,5),(-5,5)],(.6,),[(1,0),(-1,0),(0,1),(0,-1)])
