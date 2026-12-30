"""0.15/0.4 3 deg: rear foot loads with the tail root moment (x 323) of the same instant. Rigid saddle for every kept instant is done in rig2.py"""
import sys,os,json,numpy as np
HD=os.path.dirname(os.path.abspath(__file__)); R='C:/Users/a3162/vtol_cad/body/concept_thin'; sys.path[:0]=[HD,R]; os.chdir(R)
import hoop_rec4 as H; sys.modules['hoop']=H; import layout as X
LJ=json.load(open('layout.json',encoding='utf8')); p=LJ['inputs']; I=LJ['items']; p.setdefault('hoop',{}); pt,tg=X.points(p,I); q=p['hoop']; rng=np.random.default_rng(2); OUT={}
for mu in (.4,.5,.6):
    V=[]
    for fpk in (.8,1.,1.2):
        H.REC2.clear(); H.REC3.clear(); H.solve(p,q,pt,tg,'',H.grid(1.,H.T3,mus=(0.,mu)),fpk=fpk,mub=.15); Ms,Md=[np.asarray(a) for a in H.REC3[0]]
        for i,F,Rr in H.REC2:
            if i: V.append(np.concatenate([np.concatenate([np.broadcast_to(f,F[0].shape) for f in F],-1),np.concatenate([np.broadcast_to(r,F[0].shape) for r in Rr],-1),Ms,Md],-1).reshape(-1,18)); print(mu,fpk,F[0].shape,Ms.shape,flush=True)
    V=np.concatenate(V); m=np.stack([np.cross(V[:,6+3*k:9+3*k]-[308,0,58],V[:,3*k:3*k+3]) for k in (0,1)],1)
    W=np.c_[(V[:,2]+V[:,5])/100,m.sum(1)[:,:2]/5e3,V[:,13]/10]; W2=np.c_[W[:,:3],V[:,16]/10]; E=rng.normal(size=(4000,4)); ks=set().union(*[set((w@e.T).argmax(0).tolist()) for w in (W,W2) for e in np.split(E,40)])
    print(mu,'instants',len(V),'kept',len(ks),'tail My static',V[:,13].min().round(1),V[:,13].max().round(1),'with ringing',V[:,16].min().round(1),V[:,16].max().round(1),flush=True); OUT[str(mu)]=V[sorted(ks)].round(3).tolist()
json.dump(OUT,open(os.path.join(HD,'tail_edge.json'),'w'))
