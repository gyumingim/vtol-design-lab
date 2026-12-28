# 쓰지 말 것 (12-28 감사): 옆판을 굳은 것으로 봐서 구멍 몫 0.519 가 낮다. 옆판이 휘면 34 (높게 41) / 51.5 N·m
# 꼬리관 (이중) 이 긴 PLA 블록에 붙고, 블록은 옆판에 나사 자리마다 이어짐. x 334 뒤에서 M=50, V=50/0.57
import numpy as np
def run(x0,x1,scr,Epla=2700.,kb=None,ks=8000.,EIt=60e3*13886,split=None,Ib=None):
    xs=np.arange(222.,361.,1.);n=len(xs);N=4*n;K=np.zeros((N,N))
    kb=kb or Epla*1.2; Ib=Ib or 57*28**3/12-15000
    hole=lambda x:abs(x-286)<7.5; inb=lambda x:x0<x<x1 and not(split and split[0]<x<split[1])
    def beam(o,EIf):
        for i in range(n-1):
            EI=EIf(xs[i]+.5)
            if EI<=0: continue
            a=12*EI;k=a*np.array([[1,.5,-1,.5],[.5,1/3,-.5,1/6],[-1,-.5,1,-.5],[.5,1/6,-.5,1/3]]);q=[o+2*i,o+2*i+1,o+2*i+2,o+2*i+3];K[np.ix_(q,q)]+=k
    beam(0,lambda x:EIt*(.8 if hole(x) else 1)*(1 if x>230 else .45)); beam(2*n,lambda x:Epla*Ib*(.85 if hole(x) else 1) if inb(x) else 0)
    for i,x in enumerate(xs):
        if inb(x) and not hole(x): K[2*i,2*i]+=kb;K[2*n+2*i,2*n+2*i]+=kb;K[2*i,2*n+2*i]-=kb;K[2*n+2*i,2*i]-=kb
    for s in scr: i=int(np.argmin(abs(xs-s)));K[2*n+2*i,2*n+2*i]+=ks
    f=np.zeros(N);V=50e3/570;L=360-323;f[2*(n-1)]=V;f[2*n-1]=(50e3-V*L)
    u=np.linalg.solve(K+1e-6*np.eye(N),f);w=u[:2*n].reshape(-1,2);b=u[2*n:].reshape(-1,2)
    M=lambda o,EI,x:EI*(o[int(x-222)+1,1]-o[int(x-222)-1,1])/2/1e3
    Mt={x:round(M(w,EIt*(.8 if hole(x) else 1),x),1) for x in(262,270,279,286,293,300,310,323,334)};Mb={x:round(M(b,Epla*Ib*(.85 if hole(x) else 1),x),1) for x in(262,279,286,293,300,310)}
    return Mt,Mb,[round(ks*b[int(np.argmin(abs(xs-s))),0]) for s in scr],'slope',round(w[-1,1],5)
S=[229,253,300,320]
print('now C4+C5',run(222,330,S,split=(260,284)))
for E in(2025,2700,3375): print('mono E',E,run(222,334,[229,253,272,300,320],Epla=E))
for ks in(3000,20000): print('mono ks',ks,run(222,334,[229,253,272,300,320],ks=ks))
print('mono kb/2',run(222,334,[229,253,272,300,320],kb=1600))
