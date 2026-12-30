import sys,os,json,numpy as np
R=next(p for p in ('C:/Users/a3162/vtol_cad/body/concept_thin','C:/Users/a3162/Documents/GitHub/vtol-design-lab-thin/concept_thin') if os.path.isdir(p)); sys.path[:0]=[os.path.dirname(os.path.abspath(__file__)),R]; os.chdir(R)
import hoop_rec2 as H; sys.modules['hoop']=H; import layout as X
LJ=json.load(open('layout.json',encoding='utf8')); p=LJ['inputs']; I=LJ['items']
p.setdefault('hoop',{}); pt,tg=X.points(p,I); q=p['hoop']

G=H.grid; T=9
# signed load of each saddle bolt. xc = bolt centre, zb = belly height there, a = half pitch
def corners(cs,mub,fpk,LAY,toe=4.):
    H.REC2.clear(); o,r=H.solve(p,q,pt,tg,'',cs,fpk=fpk,mub=mub); out={}
    for i,My,Mx,N,Fx,Fy in H.REC2:
        for nm,xs,zb in LAY[i]:
            xc=(xs[0]+xs[1])/2; a=(xs[1]-xs[0])/2+toe; dx=(q['bar_x'][i]-xc)/1e3; dz=(q['bar_z'][i]-zb)/1e3
            m=My+dz*Fx-dx*N; mx=Mx-dz*Fy      # moved to the bolt plane centre
            for sx,x in ((-1,xs[0]),(1,xs[1])):
                pp=[N/4-sx*m*1e3/(4*a)+sy*mx*1e3/(4*33.) for sy in (1,-1)]; k=(i,nm,x); v=(max(float((-v).max()) for v in pp),max(float(v.max()) for v in pp)); w=out.get(k,(0,0)); out[k]=(max(w[0],v[0]),max(w[1],v[1]))
    return out
LAY={0:[('now',(34,106),46.),('now-notoe',(34,106),46.)],1:[('now',(256,328),60.5),('front 250',(250,328),60.5),('front 244',(244,328),60.),('256-322',(256,322),60.),('244-322',(244,322),60.),('244-316',(244,316),59.5)]}
import itertools
ALL={}
for tilt,tn in ((H.T3,'3deg'),(H.T5,'5deg')):
    for mub in (.05,.1,.15,.25):
        for mu in (.4,.5,.6):
            for fpk in (.8,1.2):
                for k,v in corners(G(1.,tilt,mus=(0.,mu)),mub,fpk,LAY).items(): kk=(tn,mub,mu)+k; w=ALL.get(kk,(0,0)); ALL[kk]=(max(w[0],v[0]),max(w[1],v[1]))
            for i in (0,1): print(tn,'bush',mub,'ground',mu,'FR'[i],{f"{k[4]} x{k[5]}":(round(v[0]),round(v[1])) for k,v in ALL.items() if k[:4]==(tn,mub,mu,i)},flush=True)
