"""12-26 새 읽기 (skin_read) 정답 시험 둘: 벽 0.45 mm 속채움 상자. python tools/skin_test.py bend|hole [h=1 nf=4 an=4]
bend = 위아래로 휨 (정답 E x 휨 정도 x 거리), hole = 위아래 껍질에 지름 10 구멍, 길이로 당김 (정답 = 구멍 난 넓은 판의 식 (Kirsch) 을 읽기와 같은 반지름 1 mm 로 평균)."""
import sys; o={a.split('=')[0]:a.split('=')[1] for a in sys.argv[1:] if '=' in a}; MD=sys.argv[1]; sys.argv=sys.argv[:1]
import fea_core as C, fea_grid as Q, fea_surf as FS, skin_read as SR, numpy as np, manifold3d as m3
h=float(o.get('h',1)); n=int(o.get('nf',4)); an=np.radians(float(o.get('an',4))); a,b,L=(30,12,30) if MD=='bend' else (40,8,40); tk=.45; Ec=8.; r0=5.
ca,sa=np.cos(an),np.sin(an); back=lambda x:np.stack([x[...,0]*ca+x[...,2]*sa,x[...,1],-x[...,0]*sa+x[...,2]*ca],-1); fwd=lambda x:np.stack([x[...,0]*ca-x[...,2]*sa,x[...,1],x[...,0]*sa+x[...,2]*ca],-1)
m=m3.Manifold.cube([a,L,b]).translate([-a/2,-L/2,-b/2]); m=m-m3.Manifold.cylinder(b+2,r0,r0,96,True) if MD=='hole' else m; q=m.rotate([0,-np.degrees(an),0]).to_mesh()
g=Q.Grid(np.asarray(q.vert_properties)[:,:3].astype(float),np.asarray(q.tri_verts),h=h,n=n,walls=1,rho=.05,org=(0,0,0),name='상자'); p=back(g.pts()); d=np.minimum(a/2-np.abs(p[...,0]),b/2-np.abs(p[...,2])); sk=(d<tk)&(g.cov>0); g.Ee=np.where(sk,3000*g.cov,Ec*g.cov).astype(np.float32); g.skin=sk; g.cov=np.where(sk,1,g.cov).astype(np.float32); g.tw=np.full(len(g.P),6.)
P,N,W=g.P,g.N,g.W; Pb,Nb=back(P),back(N); e=np.abs(N[:,1])>.99; e&=np.abs(np.abs(P[:,1])-L/2)<.05; kp=2e-4; ep=1e-3; uy=(-kp*P[:,1]*Pb[:,2]*-1) if MD=='bend' else ep*P[:,1]; K=3e4; E1=np.tile([0,1.,0],(e.sum(),1)); g.spring(P[e],K*W[e],E1); F=g.fpoint(P[e],(K*W[e]*uy[e])[:,None]*E1)
for k in (0,2): g.spring(P[e],1e-2*W[e],np.tile(np.eye(3)[k],(e.sum(),1)))
g.solve_setup(); u=g.solve(np.array([F]))[0]; k,S=FS.field(g,u); t_=np.minimum(FS.thick(g)[k],FS.solidto(g)[k]); th=(t_<.8)&(np.abs(N[k][:,1])<.2)
if MD=='hole': th&=np.hypot(Pb[k][:,0],P[k][:,1])>r0+.05
Sn=S.copy(); Sn[th]=SR.proj(S[th],N[k][th]); far=lambda x:(np.abs(x[:,1])>L/2-(10 if MD=='bend' else 8)); top=lambda x:np.abs(back(x)[:,2])>b/2-.3
if MD=='bend': ref=3000*kp*b/2; nm='E x 휨 x b/2'; vf=Pb[k][:,2]; mm=~far(P[k])&top(P[k])&(np.abs(Pb[k][:,0])<a/2-3); act=np.polyfit(P[k][mm][:,1]*0+vf[mm],Sn[mm][:,1,1],1)[0]*b/2
else:      # 멀리서의 실제 당김: 구멍에서 먼 껍질의 막 값으로 정함
    mm=top(P[k])&(np.abs(P[k][:,1])>12)&(np.abs(P[k][:,1])<15); s0=float(np.average(Sn[mm][:,1,1],weights=W[k][mm])); R,T=np.meshgrid(np.linspace(r0,r0+1,41),np.linspace(-.2,.2,81)); X_,Y_=R*np.cos(T),R*np.sin(T); w=R*(np.hypot(X_-r0,Y_)<1); sy=1+.5*(r0/R)**2*(1)+0; q2=(r0/R)**2; c2=np.cos(2*(T+np.pi/2)); c4=np.cos(4*(T+np.pi/2)); srr=.5*(1-q2)+.5*(1-4*q2+3*q2**2)*c2; stt=.5*(1+q2)-.5*(1+3*q2**2)*c2; ref=s0*float((stt*w).sum()/w.sum()); nm=f'먼 곳 {s0:.2f} x 3 의 1 mm 평균'
print(MD,'정답',round(ref,2),nm,'한 점 꼭대기 정답',round(ref if MD=='bend' else 3*s0,2)); 
for lab,s_ in (('옛 읽기',S),('새 읽기',Sn)):
    r=FS.hot(g,u,(0,1.,0),far,top,R=1.,FS=(k,s_))['층 사이']; print(' ',lab,r['MPa'],'막',r['막MPa'],r['자리'],'비',round(r['MPa']/ref,2),'막 비',round(r['막MPa']/ref,2))
if MD=='bend': print('  겉면 가운데 막 값에서 되짚은 값',round(abs(act),2),'비',round(abs(act)/ref,2))
print('새 읽기 점 몫',round(float(th.mean()),2))
