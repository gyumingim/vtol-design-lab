"""다리 시험의 발끝 당기기가 안장의 약한 자리에 설계 하중만큼 힘을 주는지. 검사 담당의 단위 하중 풀이 (raw_*o5.npz, my.py, vox*5.npz, 저장소에 없음) 를 더함. python saddle_reach.py 풀이폴더"""
import numpy as np,sys
P=sys.argv[1].rstrip('/')+'/'
spots=dict(F=[('front (95,38-43,45.8)',(94,96.6),(37,43.5),(44.8,46.8))],R=[('rear (282.6,40-44,58.7)',(281.6,283.6),(39.5,44.6),(57.7,59.7)),('rear (304,58,58)',(303,305.2),(56.8,59.2),(56.8,59))])
def use(T):
    m=np.empty((len(T),3,3)); m[:,0,0],m[:,1,1],m[:,2,2]=T[:,0],T[:,1],T[:,2]; m[:,0,1]=m[:,1,0]=T[:,3]; m[:,1,2]=m[:,2,1]=T[:,4]; m[:,0,2]=m[:,2,0]=T[:,5]
    return np.maximum(np.linalg.eigvalsh(m)[:,2]/20,np.maximum(T[:,1],np.hypot(T[:,3],T[:,4]))/11.4)
for W in 'FR':
    rx,rz=(-15.,266.) if W=='F' else (57.,277.); Fx=(26.4e3-134*abs(rx))/rz
    src=open(P+'my.py').read().split('Fx=(26.4e3')[0].replace('sys.argv[1:3]',f"('{W}o5',P+'vox{W}5.npz')").replace("np.load(f'raw_{tag}.npz')","np.load(P+f'raw_{tag}.npz')").replace('label(T>0)','_lab(T>0)').replace('from scipy.ndimage import label,convolve1d','from scipy.ndimage import label as _lab,convolve1d')
    G=dict(P=P); exec(src,G); cc=G['cc']; r=G['rho']; raw=G['S']; d,_=G['avg'](0.)
    D=[]
    for a in(1,-1): D+=[(f'fa{a:+d} 1leg',134,a*Fx,0,.5,.5),(f'fa{a:+d} FAR',134,a*Fx,0,.5,-.5),(f'fa{a:+d} 2leg',134,a*Fx,0,1,0),(f'side{a:+d} 1leg',89,0,a*54.,.5,.5),(f'side{a:+d} FAR',89,0,a*54.,.5,-.5),(f'side{a:+d} 2leg',89,0,a*54.,1,0)]
    D+=[('vert',134,0,0,.5,.5),('vert FAR',134,0,0,.5,-.5),('vert 2',134,0,0,1,0)]
    P_=117.7; T_=[(f'{n}{"" if s>0 else " FAR"}{" +press9.6kg" if v else ""}',v,x*P_,y*P_,.5,.5*s) for v in (0,94) for n,x,y in (('back(+x)',1,0),('fwd(-x)',-1,0),('out(+y)',0,1),('in(-y)',0,-1)) for s in (1,-1)]
    for nm,*B in spots[W]:
        k=np.all([(cc[:,j]>=B[j][0])&(cc[:,j]<=B[j][1]) for j in range(3)],0)
        for lab,A,sel,div in (('cell',raw,k&(r>.12),True),('2mm',{q:d[q] for q in raw},k&(r>.12),False)):
            Q={q:(A[q][sel]/r[sel][:,None] if div else A[q][sel]) for q in raw}
            f=lambda c:use(sum(w*(c[4]*Q[q+'s']+c[5]*Q[q+'a']) for q,w in(('N',c[1]),('X',c[2]),('Y',c[3])))/100).max()
            dd=sorted([(f(c),c[0]) for c in D],reverse=True); print(f'{nm} {lab}: cells {sel.sum()} design worst use {dd[0][0]:.3f} (SF {1/dd[0][0]:.2f}) {dd[0][1]}; next {dd[1][1]} {dd[1][0]:.3f}; side worst {max(u for u,n in dd if "side" in n):.3f}')
            for c in T_:
                u=f(c)
                if 'FAR' not in c[0] or u>.5*dd[0][0]: print(f'     12 kg {c[0]:24s} use {u:.3f} = {u/dd[0][0]*100:.0f} % of design -> need {12*dd[0][0]/u:.1f} kg' if c[1]==0 else f'     12 kg {c[0]:24s} use {u:.3f} = {u/dd[0][0]*100:.0f} %')
    print()
