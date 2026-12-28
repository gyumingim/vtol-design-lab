# 붐 속 모터 선 3가닥 열 계산. 1차원(길이) + 구리/관 두 덩어리, 시간 적분
import numpy as np, math
RM,KV=.045,360.   # ligpower 표
def phase(Ib,V):
    rpm=np.interp(Ib*V,[94,170,248,314,395,464,537,716,923],[2927,3658,4178,4540,4874,5153,5486,5908,6393])
    I=Ib
    for _ in range(50):
        Vm=min(V,rpm/KV+I*RM); I=Ib*V/Vm
    return I, .8165*I, Vm/V
G=9.81; SB=5.67e-8
def hout(dT,D,v):
    n=1.32*(max(dT,.5)/D)**.25
    if v>0:
        Re=v*D/1.7e-5; f=.62*Re**.5*.71**(1/3)/(1+(.4/.71)**(2/3))**.25+.3; n=max(n,f*.027/D)
    return n+.85*4*SB*(308+dT/2)**3
W={18:(.75e-6,2.3e-3,10.8e-3),16:(1.267e-6,3.0e-3,19e-3),14:(2.07e-6,3.5e-3,28e-3)}
def sim(segs,prof,Ta=35.,spread=False,dt=.5,wash=6.,hubT=None,T0=None):
    """segs: list (awg,x0,x1); x 315 붐 안으로. 프롭 바람은 x>396"""
    Ta=float(Ta); dx=.01; X=np.arange(segs[0][1],segs[-1][2],dx*1000)+5
    awg=np.array([[a for a,p,q in segs if p<=x<q][0] for x in X])
    A=np.array([W[a][0] for a in awg]); d=np.array([W[a][1] for a in awg]); m=np.array([W[a][2] for a in awg])
    Cw=3*(A*8960*385+(m-A*8960).clip(0)*1200); n=len(X)
    De=np.where(X<344,.028,.025); Ct=(math.pi/4*(.025**2-.023**2)+np.where(X<344,math.pi/4*(.028**2-.026**2),0))*1600*900
    Tw=np.full(n,Ta) if T0 is None else T0[0].copy(); Tt=np.full(n,Ta) if T0 is None else T0[1].copy(); out=[]
    t=0
    for Irms,dur in prof:
        for _ in range(int(dur/dt)):
            q=3*Irms**2*1.724e-8*1.03/A*(1+.00393*(Tw-20))
            dT=Tw-Tt; Tm=273+(Tw+Tt)/2
            if spread: # 가닥이 따로 떨어짐
                per=3*math.pi*d; cond=3*2*math.pi*.028/np.log(2*11.5e-3/d)*.75; ct=.10
            else:
                per=(math.pi+3)*d; cond=2*math.pi*.028/np.log(.023/(2.15*d))*1.3; ct=.05
            g=cond+per*.85*4*SB*Tm**3+ct
            g=1/(1/g+math.log(d.mean()/(2*math.sqrt(A.mean()*1.4/math.pi)))/(2*math.pi*.25)/3)
            ho=np.array([hout(a-Ta,D,wash if x>396 else 0) for a,D,x in zip(Tt,De,X)])
            ax=np.zeros(n); f=3*390*(A[1:]+A[:-1])/2*(Tw[1:]-Tw[:-1])/dx**2; ax[:-1]+=f; ax[1:]-=f
            at=np.zeros(n); f=30*7.5e-5*(Tt[1:]-Tt[:-1])/dx**2; at[:-1]+=f; at[1:]-=f
            Qi=g*dT; Tw+=dt*(q-Qi+ax)/Cw; Tt+=dt*(Qi-ho*math.pi*De*(Tt-Ta)+at)/Ct; t+=dt
        out.append((Tw.max(),Tt.max(),Tt[X>396].max(),Tw.copy(),Tt.copy()))
    return out
if __name__=='__main__':
    C={'hover':phase(11,22),'wind':phase(20,22),'39.5':phase(38.4,24),'52':phase(52,22)}
    print({k:tuple(round(x,2) for x in v) for k,v in C.items()})
    h,w,mx,pk=[C[k][1] for k in('hover','wind','39.5','52')]
    cfg={'18 전부':[(18,315,625)],'16 전부':[(16,315,625)],'14 전부':[(14,315,625)],'18+모터선16':[(18,315,505),(16,505,625)]}
    for spread in(False,True):
        print('선', '펼침' if spread else '묶음')
        for k,s in cfg.items():
            r=sim(s,[(h,300),(h,900)],spread=spread); st=(r[1][3],r[1][4])
            row=[('호버300s',r[0]),('호버 끝없이',r[1])]
            row.append(('+20A 60s',sim(s,[(w,60)],spread=spread,T0=st)[0]))
            for nm,I in(('39.5A',mx),('52A',pk)):
                q=sim(s,[(I,5),(I,5)],spread=spread,T0=st,dt=.25); row+= [(nm+' 5s',q[0]),(nm+' 10s',q[1])]
            print(k,' | '.join(f'{n} 선{a[0]:.0f} 관{a[1]:.0f}/{a[2]:.0f}' for n,a in row))
    print('바람 없음(프롭 바람 0):');
    for k in cfg: r=sim(cfg[k],[(h,1200)],wash=0)[0]; print(k,round(r[0]),round(r[1]))
    print('10도 공기'); 
    for k in cfg: r=sim(cfg[k],[(h,1200)],Ta=10)[0]; print(k,round(r[0]),round(r[1]))
    # 관 50도까지 걸리는 시간
    for k in cfg:
        for nm,I in(('hover',h),('wind',w)):
            T0=None;t=0
            while t<1200:
                r=sim(cfg[k],[(I,5)],T0=T0)[0];T0=(r[3],r[4]);t+=5
                if r[1]>=50: break
            print(k,nm,'관 50도까지',t)
    # 관을 50도 아래로 두는 배터리 전류
    for k in cfg:
        lo,hi=2,40
        for _ in range(12):
            m=(lo+hi)/2; lo,hi=(m,hi) if sim(cfg[k],[(phase(m,22)[1],1200)],dt=1)[0][1]<50 else (lo,m)
        print(k,'계속 A(배터리)',round(lo,1))
    # 낮은 쪽: 듀티 = 제조사 표의 스로틀 (10.36 A 58 %, 19.34 A 75 %)
    lo=[.8165*11/.59,.8165*20/.76,.8165*40]
    print('낮은 쪽 상전류',[round(x,1) for x in lo])
    for k in cfg:
        r=sim(cfg[k],[(lo[0],300),(lo[0],900),(lo[1],60),(lo[2],10)]); print(k,[(round(a[0]),round(a[1])) for a in r])
