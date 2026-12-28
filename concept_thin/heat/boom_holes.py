import numpy as np, math
R,r=12.5,11.5; t=1.;Rm=12.
def sec(a,face):  # 구멍 지름 a, 옆면. 순단면 Z: 위아래 휨 / 옆 휨 (중심 옮김 포함)
    th=np.linspace(-np.pi,np.pi,72001); half=math.asin(a/2/Rm); k=np.abs(th)>half; dA=Rm*t*(th[1]-th[0])
    y=Rm*np.cos(th[k]); z=Rm*np.sin(th[k]); A=len(y)*dA; yc=y.mean(); Iz=(z*z).sum()*dA; Iy=((y-yc)**2).sum()*dA
    return A,Iz/12.5,Iy/(12.5+abs(yc)),Iy/abs(12.5*math.cos(half)-yc)
Z0=math.pi/32*(25**4-23**4)/25
for a in(9,9.5):print(a,'Z 원래',round(Z0),'순',[round(v,1) for v in sec(a,0)])
A,Zv,Zl,Ze=sec(9.5,0)
def arm(x,front,m=(.2437,.0365,.082)):
    tip,es,j=(-210,-140,-8) if front else(625,540,440); hub=137 if front else 307; end=-240 if front else 655
    f=lambda x0:sum(q*abs(c-x0) for q,c in zip(m,(tip,es,j)) if (c<x0 if front else c>x0))+.113e-3*abs(end-x0)**2/2
    return f(x)/f(hub)
for nm,x,fr,M36,M72 in(('앞 -80',-80,1,14.8,40.2),('앞 -95',-95,1,14.8,40.2),('뒤 497',497,0,15.7,31.5),('뒤 500',500,0,15.7,31.5)):
    k=arm(x,fr); L=abs(x-(-210 if fr else 625))
    cs={'착지 3.6':(M36*k,0),'착지 7.2':(M72*k,0),'모터 100 %':(45.5*L/1e3,0),'손으로 옆 50 N':(0,50*L/1e3),'착지 3.6 (모두 옆이라고 봄)':(0,M36*k)}
    out=[]
    for n,(Mv,Ml) in cs.items():
        sv=Mv*1e3/Zv; hv=Mv*1e3/Zv*(4.75/12.5); 
        for Kt in(3,5): out.append((n,Kt,round(200/max(sv,Kt*Ml*1e3/Z0+ (Kt-1)*hv+1e-9),1)))
    print(nm,round(k,3),out)
# 떨어지는 꼬리선
for awg,Rm_ in((26,.133),(28,.213)): print(awg,'꼬리 선 .84 m 왕복, 서보 하나 0.3/1 A 전압',[round(2*.84*Rm_*1.05*I,2) for I in(.3,1.)])
