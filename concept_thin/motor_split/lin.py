import sys,json; sys.path[:0]=['C:/Users/a3162/Documents/GitHub/vtol-design-lab-thin/concept_thin','C:/Users/a3162/AppData/Local/Temp/claude/s/066232204896/scratchpad/r9']
import numpy as np, itertools, layout as X, land
p=json.loads(json.dumps(X.P)); PK,pk=X.packing(p); pos={q['k']:q['c'] for q in PK if 'c' in q}; I=X.balance(p,pos)[0]; pt,tg=X.points(p,I); b=p['boom_y']
mot=np.array([(p['xf'],b,90),(p['xf'],-b,90),(p['xr'],b,90),(p['xr'],-b,90)])/1e3
def TT(Th):
    f=np.zeros((4,3)); f[:,2]=np.array(Th)*4.644*9.81; o=X.flight(pt,mot,f); T=[]
    for s in (1,-1):
        c=dict(X.cutset(p,pt,tg,s)[1]['날개 뿌리 y 110']); c['fr']=None; c['foot']=mot[:,1]*s>.3; T.append(float(land.cuts(o,pt,mot,dict(a=c))['a']['M'][0,1]))
    return np.array(T)
T0=TT([0]*4); B=np.array([TT(e)-T0 for e in np.eye(4)]); t=TT([.3,.7,.1,.9]); print('affine check',t,T0+np.array([.3,.7,.1,.9])@B)
k=83.5/63
def load(u):
    T=T0+np.asarray(u)@B; F=-T/.079; PR=F[0]*(1+k)-k*F[1]; PL=F[1]*(1+k)-k*F[0]
    return abs(PR-PL)/2*.0785, max(abs(PR),abs(PL)), T.round(1)
exec(open('C:/Users/a3162/AppData/Local/Temp/claude/s/066232204896/scratchpad/r9/mix.py',encoding='utf8').read().split('amp=lambda')[0])
H=.393; g=np.linspace(-1,1,21)
for u in ([.375,.375,.411,.411],[1,0,0,1],[0,1,1,0]): print('u',u,load(u))
for cap in (.4,.5,.68,.81,1.):
    m=[(0,),(0,)]; q=mix(0,-.036,cap,H,H); print('CAP',cap,'level hover',q.round(2),load(q))
    for th in np.linspace(.1,1,10):
        for r,pp in itertools.product(g,g):
            for y in (cap,-cap):
                u=mix(r,pp,y,th,max(th,.5*th+.5*H)); L=load(u)
                for i in (0,1):
                    if L[i]>m[i][0]: m[i]=(round(L[i],1),round(th,2),round(r,1),round(pp,1),y,u.round(2).tolist(),L[2].tolist())
    print('  max twist',m[0]); print('  max plate N',m[1])
    for st in (0,1):
        w=[0,0]
        for mo in range(4):
            for th in np.linspace(.1,1,10):
                for r,pp in itertools.product(g[::2],g[::2]):
                    for y in (cap,0,-cap):
                        u=mix(r,pp,y,th,max(th,.5*th+.5*H)); u[mo]=st; L=load(u); w=[max(w[0],L[0]),max(w[1],L[1])]
        print('  one motor stuck',st,'twist %.1f plate %.0f'%tuple(w),flush=True)
C=list(itertools.product((0,1),repeat=4)); print('any motor 0..1 corners',max((load(u)[0],u) for u in C),max((load(u)[1],u) for u in C))
