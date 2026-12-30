import sys,os,json,numpy as np
R=next(p for p in ('C:/Users/a3162/vtol_cad/body/concept_thin','C:/Users/a3162/Documents/GitHub/vtol-design-lab-thin/concept_thin') if os.path.isdir(p)); sys.path[:0]=[os.path.dirname(os.path.abspath(__file__)),R]; os.chdir(R)
import hoop_rec3 as H; sys.modules['hoop']=H; import layout as X
LJ=json.load(open('layout.json',encoding='utf8')); p=LJ['inputs']; I=LJ['items']
p.setdefault('hoop',{}); pt,tg=X.points(p,I); q=p['hoop']

# worst instants for each saddle bolt (foot forces, both feet) -> worst246.json, for the solid saddle model
G=H.grid; XS=((34.,106.),(246.,328.)); ZB=(46.,60.); W=((1.,1.),(.8,1.2)); OUT={}
for mub in (.05,.1,.15,.25):
    for mu in (.4,.5,.6):
        for tn,tilt in (('3',H.T3),('5',H.T5)):
            for fpk in (.8,1.2):
                H.REC2.clear(); H.solve(p,q,pt,tg,'',G(1.,tilt,mus=(0.,mu)),fpk=fpk,mub=mub)
                for i,F,R in H.REC2:
                    c=np.array([sum(XS[i])/2,0,ZB[i]]); M=sum(np.cross((r-c)/1e3,f) for r,f in zip(R,F)); N=F[0][...,2]+F[1][...,2]
                    for j,sx in enumerate((-1,1)):
                        for sy in (1,-1):
                            pl=-(N/4-sx*M[...,1]*1e3/(4*((XS[i][1]-XS[i][0])/2+4))+sy*W[i][j]*M[...,0]*1e3/132); k=np.unravel_index(pl.argmax(),pl.shape)
                            for kind,val in (('pull',pl),('push',-pl)):
                                k=np.unravel_index(val.argmax(),val.shape); v=float(val[k]); K=f'{mub} {mu} {tn} {"FR"[i]} {XS[i][j]:g} {"RL"[(1-sy)//2]} {kind}'
                                if v>OUT.get(K,dict(v=0))['v']: OUT[K]=dict(v=round(v),F=[f[k].round(1).tolist() for f in F],R=[r[k].round(1).tolist() for r in R])
        print(mub,mu,{K:o['v'] for K,o in OUT.items() if K.startswith(f'{mub} {mu} ')},flush=True)
        json.dump(OUT,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'worst246.json'),'w'))
