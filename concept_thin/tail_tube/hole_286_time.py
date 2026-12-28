import sys,json; sys.path.insert(0,'C:/Users/a3162/Documents/GitHub/vtol-design-lab-thin/concept_thin')
import numpy as np, layout as X, hoop, axleg, glass
p=json.loads(json.dumps(X.P)); PK,pk=X.packing(p); pos={q['k']:q['c'] for q in PK if 'c' in q}; I=X.balance(p,pos)[0]; pt,tg=X.points(p,I); q=p['hoop']; S={}
Z=dict(v=734,l=362,ov=424,ol=212)
for mub,fpk in ((.05,.8),(.15,.8),(.15,1.2)):
    cs=hoop.grid(1.); o=axleg.fall(q,pt,cs,T=.16,fpk=fpk,mub=mub); c=X.cutset(p,pt,tg,1)[1]['꼬리관 뿌리']
    for x in (.323,):
        a=np.array([x,0,.0735]); M0=glass.cut(o,c['sel'],(),a)[0]
        for dy,M in ((0,M0),(1,glass.sdof(M0,c['fr'],o['dt']))):
            for n,a_,b_ in (('Ri12',3.644,8.4),('Ri11 slit',2.83*1.05,6.64*1.05)): S[n,x]=max(S.get((n,x),0),.519*float((a_*abs(M[...,1])+b_*abs(M[...,2])).max()))
for k,v in S.items(): print('P2',k,round(v,1),flush=True)
