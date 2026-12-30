"""time-stepped landing: keep the instants on the outer edge of the load set for each saddle (support points in 200 directions of the load on both feet), for the solid saddle model"""
import sys,os,json,numpy as np
HD=os.path.dirname(os.path.abspath(__file__)); R=next(p for p in ('C:/Users/a3162/vtol_cad/body/concept_thin',) if os.path.isdir(p)); sys.path[:0]=[HD,R]; os.chdir(R)
import hoop_rec3 as H; sys.modules['hoop']=H; import layout as X
LJ=json.load(open('layout.json',encoding='utf8')); p=LJ['inputs']; I=LJ['items']; p.setdefault('hoop',{}); pt,tg=X.points(p,I); q=p['hoop']
rng=np.random.default_rng(1); OUT={}
for mub,mu,tn in ((.15,.4,'3'),(.15,.5,'3'),(.15,.6,'3'),(.15,.6,'5'),(.25,.3,'3')):
    acc={0:[],1:[]}
    for fpk in (.8,1.,1.2):
        H.REC2.clear(); H.solve(p,q,pt,tg,'',H.grid(1.,H.T3 if tn=='3' else H.T5,mus=(0.,mu)),fpk=fpk,mub=mub)
        for i,F,Rr in H.REC2:
            c=np.array([q['bar_x'][i],0,q['bar_z'][i]]); a=[]
            for f,r in zip(F,Rr): m=np.cross((r-c)/1e3,f); a.append(np.concatenate([f/100,m/20],-1).reshape(-1,6))
            V=np.concatenate(a,1); FF=np.concatenate([np.broadcast_to(f,F[0].shape).reshape(-1,3) for f in F]+[np.broadcast_to(r,F[0].shape).reshape(-1,3) for r in Rr],1); acc[i].append((V,FF))
    for i in (0,1):
        V=np.concatenate([a for a,_ in acc[i]]); FF=np.concatenate([b for _,b in acc[i]])
        n=rng.normal(size=(400,12)); S6=V[:,:6]+V[:,6:]; D6=V[:,:6]-V[:,6:]; E=np.concatenate([np.eye(12),-np.eye(12),n]); ks=set((V@E.T).argmax(0).tolist())
        m=rng.normal(size=(200,6)); ks|=set((S6@m.T).argmax(0).tolist())|set((D6@m.T).argmax(0).tolist()); ks=sorted(ks)
        OUT[f"{mub} {mu} {tn} {'FR'[i]}"]=[dict(F=FF[k,:6].reshape(2,3).round(2).tolist(),R=FF[k,6:].reshape(2,3).round(2).tolist()) for k in ks]
        print(mub,mu,tn,'FR'[i],'instants',len(V),'kept',len(ks),'max foot Fz',round(float(FF[:,[2,5]].max())),flush=True)
json.dump(OUT,open(os.path.join(HD,'edge.json'),'w'))
