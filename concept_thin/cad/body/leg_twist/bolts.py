import sys,os,json,numpy as np
R=next(p for p in ('C:/Users/a3162/vtol_cad/body/concept_thin','C:/Users/a3162/Documents/GitHub/vtol-design-lab-thin/concept_thin') if os.path.isdir(p)); sys.path[:0]=[os.path.dirname(os.path.abspath(__file__)),R]; os.chdir(R)
import hoop_rec as H; sys.modules['hoop']=H; import layout as X
LJ=json.load(open('layout.json',encoding='utf8')); p=LJ['inputs']; I=LJ['items']
p.setdefault('hoop',{}); pt,tg=X.points(p,I); q=p['hoop']
def ev(tag,cs,mf):
    H.REC.clear()
    for mub,fpk in mf: r=H.solve(p,q,pt,tg,'',cs,fpk=fpk,mub=mub)[1]
    print(tag,'old formula screw_N',r['screw_N'],flush=True)
    for i in (0,1):
        A=[a for a in H.REC if a[0]==i]; My,Mx,N=[np.concatenate([a[k].reshape(-1) for a in A]) for k in (1,2,3)]*1
        o=(My*1e3/160+Mx*1e3/164-N/4); j=o.argmax(); print(' FR'[i+1],'old max',round(float(o.max())),'there My',round(float(My[j]),1),'Mx',round(float(Mx[j]),1),'N',round(float(N[j])),'| max My',round(float(My.max()),1),'Mx',round(float(Mx.max()),1))
        for P,yo,yi in ((72,41,24),(66,41,24),(64,41,24),(72,41,22)):
            L=P+8; a,b=2*yo,yo+yi; k=Mx*1e3/(2*(a*a+b*b)); to=My*1e3/(4*L)+k*a-N/8; ti=My*1e3/(4*L)+k*b-N/8; c=np.maximum(to,0)+np.maximum(ti,0); print('   pitch',P,'y',yi,yo,'outer bolt',round(float(to.max())),'inner',round(float(ti.max())),'corner',round(float(c.max())),'twist about y32.5 Nmm',round(float((np.maximum(to,0)*(yo-32.5)-np.maximum(ti,0)*(32.5-yi)).max())),flush=True)
G=H.grid
ev('3.6 km/h 3deg',G(1.),((.05,.8),(.15,.8),(.15,1.2)))
ev('3.6 km/h 5deg',G(1.,H.T5),((.15,1.2),))
ev('one foot caught',[dict(mu=[10. if i==k else .4 for i in range(4)],vx=a*v,vy=b*v,v=1.) for k in range(4) for a,b in ((1,0),(-1,0),(0,1),(0,-1)) for v in (1.,2.)],((.15,1.2),))
