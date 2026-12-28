import sys,json; sys.path.insert(0,'C:/Users/a3162/Documents/GitHub/vtol-design-lab-thin/concept_thin')
import numpy as np, layout as X, hoop, axleg, glass, land
p=json.loads(json.dumps(X.P)); PK,pk=X.packing(p); pos={q['k']:q['c'] for q in PK if 'c' in q}; I=X.balance(p,pos)[0]; pt,tg=X.points(p,I); q=p['hoop']
XS=[.200,.222,.240,.260,.286,.300,.310,.323,.334,.360,.380,.400,.430,.460,.490,.520]; C0=X.cutset(p,pt,tg,1)[1]; fr=C0['꼬리관 뿌리']['fr']; tl=tg=='tail'
print('tail mass kg',round(pt[tl,0].sum(),4),'cg x',round((pt[tl,0]*pt[tl,1]).sum()/pt[tl,0].sum(),4),'fr Hz',round(fr,2),'total',round(pt[:,0].sum(),3)); zt=.0735
S={x:dict(Mv=0,Ml=0,R=0,Mv0=0,at=None) for x in XS}
for mub,fpk in ((.05,.8),(.05,1.2),(.15,.8),(.15,1.2)):
    cs=hoop.grid(1.); o=axleg.fall(q,pt,cs,T=.16,fpk=fpk,mub=mub)
    for x in XS:
        M0=glass.cut(o,tl&(pt[:,1]>x),(),np.array([x,0,zt]))[0]; M=glass.sdof(M0,fr,o['dt']); s=S[x]; r=np.hypot(M[...,1],M[...,2]); s['Mv0']=max(s['Mv0'],float(abs(M0[...,1]).max())); s['Mv']=max(s['Mv'],float(abs(M[...,1]).max())); s['Ml']=max(s['Ml'],float(abs(M[...,2]).max()))
        if r.max()>s['R']: i=np.unravel_index(r.argmax(),r.shape); s['R']=float(r.max()); s['at']=(cs[i[1]],mub,fpk,round(float(M[i][1]),1),round(float(M[i][2]),1))
for x in XS: print('LAND',round(x*1e3),{k:(round(v,1) if isinstance(v,float) else v) for k,v in S[x].items()},flush=True)
# 비행: layout.loads 의 식 그대로, 자르는 자리만 더함
ocs=X.cutset; opl=X.parts_load; F={}
def cs2(*a):
    f,C=ocs(*a); C.update({f'꼬@{x}':dict(sel=tl&(pt[:,1]>x),foot=np.zeros(4,bool),at=np.array([x,0,zt]),fr=fr) for x in XS}); return f,C
def pl2(M,p_,**k):
    F[len(F)]={x:np.abs(np.asarray(M[f'꼬@{x}'])).max(0) for x in XS}; return opl(M,p_,**k)
X.cutset=cs2; X.parts_load=pl2; J=dict(T=1.,tail=1.,outer=1.,boom=1.,tail2=1.); X.hoop.run=lambda *a,**k:dict(cases=[dict(frame={}),dict(frame={})],joint_loads={'3.6':J,'7.2':J}); X.joints.checks=lambda *a:[]; X.joints.hand=lambda *a:[]
L=X.loads(p,I)
for nm,(k,v) in zip([n for n in L['cases'] if '착지' not in n],F.items()): print('FLY',nm,{round(x*1e3):[round(float(w),1) for w in v[x][1:]] for x in XS},flush=True)
print(L['cases'].get('꼬리 양력 100 km/h, CL 0.8'))
g=np.radians(36); S1=.36*(.16+.12)/2; Fv=.5*1.225*(100/3.6)**2*S1*.8; N=2*Fv*np.cos(g)
print('CL0.8 vertical N',round(N,1),{round(x*1e3):round(N*(.93-x),1) for x in XS}); U=7.5; Ng=.5*1.225*(100/3.6)*U*4.4*2*S1*np.cos(g)**2; print('gust est 7.5 m/s N',round(Ng,1),{round(x*1e3):round(Ng*(.93-x),1) for x in XS})
