
import sys,os,io,contextlib,math,json; sys.path.insert(0,'tools')
import fea_core as C, fea_grid as Q, fea_surf as SF, numpy as np, manifold3d as m3
man=lambda m:(lambda q:(np.asarray(q.vert_properties)[:,:3].astype(float),np.asarray(q.tri_verts)))(m.to_mesh())
R={}
def strip(t,h,ang,sh,n):
    L,b=8*h,max(3*h,6.); a=math.radians(ang); r=np.array([[1,0,0],[0,math.cos(a),-math.sin(a)],[0,math.sin(a),math.cos(a)]]); V,F=man(m3.Manifold.cube([L,b,t]).translate([0,-b/2,-t/2])); V=V@r.T
    with contextlib.redirect_stdout(io.StringIO()):
        g=Q.Grid(V,F,h=h,n=n,walls=99,org=V.min(0)-np.array([1e-3,sh*h,sh*h])); y=r[:,1]; M=100*b*t**3/12/(t/2); e0,e1=g.N[:,0]<-.99,g.N[:,0]>.99; g.spring(g.P[::7],1e-4); g.solve_setup()
        U=g.solve(np.array([g.patch(e1,(100*b*t,0,0),(0,0,0),(L,0,0))+g.patch(e0,(-100*b*t,0,0),(0,0,0),(0,0,0)),g.patch(e1,(0,0,0),M*y,(L,0,0))+g.patch(e0,(0,0,0),-M*y,(0,0,0))]))
    ex=lambda x:np.abs(x[:,0]-L/2)>L/4; o=[]
    for u in U:
        H=SF.hot(g,u,(0,1,0),ex); H0=SF.hot(g,u,(0,1,0),ex,fix=False); old=Q.hot(g,g.stress(u),(0,1,0),ex); o+= [H['층 안']['MPa']/100,H0['층 안']['MPa']/100,(old['층 안']['MPa']/100 if old else 0)]
    g.S.free(); print(f't={t} h={h} n={n} roll={ang} sh={sh}: tension new {o[0]:.2f} nofix {o[1]:.2f} old {o[2]:.2f} | bend new {o[3]:.2f} nofix {o[4]:.2f} old {o[5]:.2f}',flush=True); R[f'판 t={t} h={h} n={n} roll={ang} sh={sh}']=o
def hole(d,t,h,Wd,H,n):
    with contextlib.redirect_stdout(io.StringIO()):
        V,F=man((m3.Manifold.cube([Wd,H,t]).translate([-Wd/2,-H/2,0])-m3.Manifold.cylinder(20,d/2,d/2,128).translate([0,0,-5])).rotate([0,0,20])); g=Q.Grid(V,F,h=h,n=n,walls=99); a=math.radians(20); e=np.array([-math.sin(a),math.cos(a),0]); f=0
        for q in (1,-1): k=(g.N@e)*q>.99; f=f+g.fpoint(g.P[k],q*e[None]*g.W[k][:,None])
        g.spring(g.P[::50],1e-4); g.solve_setup(); u=g.solve(f[None]*10)[0]
    nom=10*Wd/(Wd-d); tr=(2+(1-d/Wd)**3)*nom; ex=lambda x:np.abs(x@e)>H*.3; o=[SF.hot(g,u,e,ex,R=r_)['층 사이']['MPa']/tr for r_ in (1.,.6)]+[SF.hot(g,u,e,ex)['층 사이']['한점꼭대기MPa']/tr,Q.hot(g,g.stress(u),e,ex)['층 사이']['MPa']/tr]; g.S.free(); print(f'hole d={d} t={t} h={h} n={n}: R1 {o[0]:.2f} R0.6 {o[1]:.2f} point {o[2]:.2f} old {o[3]:.2f}',flush=True); R[f'구멍 d={d} t={t} h={h} n={n}']=o
json_=json.load(open("results_2m/fea_surf_verify.json",encoding="utf8")) if os.path.exists("results_2m/fea_surf_verify.json") else {}
for t in () if "구멍" in sys.argv else (.42,.87,1.32,2.,3.):
    for h,n in ((3.,6),(1.5,6),(3.,12),(1.5,12)):
        for ang,sh in ((0,.1),(0,.6),(20,.3)): strip(t,h,ang,sh,n)
for t,h in ((3.,3.),(1.32,3.),(1.32,1.5)): hole(10.,t,h,40.,64.,6)
hole(3.4,3.,1.5,20.,30.,6); hole(3.4,1.32,1.5,20.,30.,6)
json.dump({**json_,**R},open('results_2m/fea_surf_verify.json','w',encoding='utf8'),ensure_ascii=False,indent=1)
