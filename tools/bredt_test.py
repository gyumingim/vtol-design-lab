"""12-26 정답 시험: 벽 0.45 mm 닫힌 상자를 비틀어 (브레트 식) fea_surf 읽기와 skin_read 읽기를 견줌. python tools/bredt_test.py h=1 n=4 an=4 s=30:12:30 skin=1"""
import os,sys; o={a.split('=')[0]:a.split('=')[1] for a in sys.argv[1:]}; sys.argv=sys.argv[:1]
import fea_core as C, fea_grid as Q, fea_surf as FS, numpy as np, manifold3d as m3
h=float(o.get('h',1)); a,b,L=(float(v) for v in o.get('s','30:12:30').split(':')); f=float(o.get('off',.0)); rho=float(o.get('rho',.05)); tk=.45
an=float(o.get('an',0)); ca,sa=np.cos(np.radians(an)),np.sin(np.radians(an)); q=m3.Manifold.cube([a,L,b]).translate([f,0,f]).rotate([0,-an,0]).to_mesh(); n=int(o.get('n',round(h/.5))); back=lambda x:np.stack([x[...,0]*ca+x[...,2]*sa,x[...,1],-x[...,0]*sa+x[...,2]*ca],-1)
g=Q.Grid(np.asarray(q.vert_properties)[:,:3].astype(float),np.asarray(q.tri_verts),h=h,n=n,walls=1,rho=.05,org=(0,0,0),name='닫힌 상자')
vf=0
D5=.5     # G-code 처럼 0.5 칸에 놓인 양으로 (벽 띠 0.45 의 부피 몫), 한 칸 안에서는 고르게
def band(q):
    p=back(q); d=np.minimum(np.minimum(p[...,0]-f,f+a-p[...,0]),np.minimum(p[...,2]-f,f+b-p[...,2])); return (d>=0)&(d<tk)
ctr=(np.floor(g.pts()/D5+1e-6)+.5)*D5; ss=(np.arange(6)+.5)/6-.5; vf=np.mean([band(ctr+np.array([i,0,k])*D5) for i in ss for k in ss],0).astype(np.float32); fr=vf*g.cov if g.d>=.49 else np.minimum(vf,1)*g.cov; tk0=tk; tk=1.; sk=(vf>0)&(g.cov>0); Ec=float(C.core_E(np.array([rho]))[0]); 
if 'skin' in o:
    p_=back(g.pts()); d_=np.minimum(np.minimum(p_[...,0]-f,f+a-p_[...,0]),np.minimum(p_[...,2]-f,f+b-p_[...,2])); vf=((d_<.45)&(g.cov>0)).astype(np.float32)*g.cov
g.Ee=np.where(sk,3000*vf+Ec*(1-vf)*g.cov,Ec*g.cov).astype(np.float32); g.skin=vf>.3; sk=g.skin; tk=tk0; g.cov=np.where(sk,1,g.cov).astype(np.float32); g.tw=np.full(len(g.P),6.)
P,N,W=g.P,g.N,g.W; c0=np.array([f+a/2,0,f+b/2]); c=np.array([c0[0]*ca-c0[2]*sa,0,c0[0]*sa+c0[2]*ca]); Pb=back(P); Nb=back(N); e0=(N[:,1]<-.99); e1=(N[:,1]>.99); th=1e-3   # rad/mm
t=np.zeros((len(P),3)); t[e1,0]=th*L*(P[e1,2]-c[2]); t[e1,2]=-th*L*(P[e1,0]-c[0]); K=3e3; E=np.eye(3); F=0
for m in (e0,e1):
    for k in (0,2): dd=np.tile(E[k],(m.sum(),1)); g.spring(P[m],K*W[m],dd); F=F+g.fpoint(P[m],(K*W[m]*t[m,k])[:,None]*dd)
    g.spring(P[m],1e-2*W[m],np.tile(E[1],(m.sum(),1)))
g.solve_setup(); u=g.solve(np.array([F]))[0]
# 실제로 생긴 비틀림: 겉면 두 단면의 변위에서
U=lambda y:np.array([ (lambda i,s:np.einsum('a,ax->x',Q.shp(s)[0][0],u[g.con[i[0]]]))(*g.locate(np.array([x]))) for x in (c+np.array([-(a/2-.2)*ca,y,-(a/2-.2)*sa]),c+np.array([(a/2-.2)*ca,y,(a/2-.2)*sa]))])
tw=[-((U(y)[1]-U(y)[0])@np.array([-sa,0,ca]))/(a-.4) for y in (L*.3,L*.7)]; r=(tw[1]-tw[0])/(L*.4)
Am=(a-tk)*(b-tk); s=2*(a+b-2*tk); G=3000/2/(1+.35 if 0 else 1.36); tau=G*2*Am*abs(r)/s
print('읽은 점 몫',round(len(FS.field(g,u)[0])/len(P),2)); print(f'h {h} n {n} 각 {an} off {f} rho {rho} core E {Ec:.1f} 비틀림 {r:.2e} 브레트 전단 {tau:.2f} MPa → 층 사이(전단) 정답 {tau*20/11.4:.2f}')
import skin_read as SR
ex=lambda x:(x[:,1]<L*.33)|(x[:,1]>L*.67); k,S=FS.field(g,u)
for nm,s_ in (('옛 읽기',S),('면 안만',SR.proj(S,N[k]))):
    R=FS.hot(g,u,(0,1.,0),ex,None,R=1.,FS=(k,s_)); print('  ',nm,{a:(v['MPa'],'막',v['막MPa'],v['자리']) for a,v in R.items()},'정답 대비',round(R['층 사이 (전단 11.4)']['MPa']/(tau*20/11.4),2),'막',round(R['층 사이 (전단 11.4)']['막MPa']/(tau*20/11.4),2))
