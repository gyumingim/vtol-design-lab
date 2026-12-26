# ArduPilot Plane-4.7.3 AP_MotorsMatrix::output_armed_stabilizing, quad X, no thrust boost (4 motors)
import numpy as np, itertools
R=np.array([-.5,.5,-.5,.5]);P=np.array([.5,.5,-.5,-.5]);Y=np.array([.5,-.5,-.5,.5]) # FR FL RR RL ; +yaw loads FR+RL
def mix(r,p,y,t,avg,head=.2):
    avg=min(max(avg,t),1); best=min(.5,avg); o=r*R+p*P
    room=np.where(y*Y>0,1-(best+o),best+o); al=min(1,(np.maximum(room,0)/.5).min()); al=max(al,head); y=np.clip(y,-al,al)
    o=o+y*Y; lo,hi=o.min(),o.max(); s=1
    if hi-lo>1: s=1/(hi-lo)
    if avg+lo<0: s=min(s,-avg/lo)
    hi*=s;lo*=s;b=-lo;a=t-b
    if s<1 or a<0:a=0
    elif a>1-(b+hi): a=1-(b+hi)
    return b+a+s*o
amp=lambda u:(u[0]+u[3]-u[1]-u[2])/4
H=.393; M=138. # N·m plate twist per unit amp (0.5 -> 69)
g=np.linspace(-1,1,21)
for cap in (.3,.4,.5,.78,1.):
    for nm,ts in (('hover t=.393',[H]),('hover..0.70',np.linspace(.2,.7,11)),('any t',np.linspace(0,1,21))):
        best=(0,)
        for t in ts:
            av=max(t,t*.5+H*.5)
            for r,p in itertools.product(g,g):
                u=mix(r,p,cap,t,av)
                a=amp(u)
                if a>best[0]: best=(a,t,r,p,u.round(2))
        u0=mix(0,-.035,cap,ts[0] if len(ts)==1 else .6,H)
        print(cap,nm,'amp %.3f M %.1f'%(best[0],best[0]*M),best[1:],'level',u0.round(2),'amp %.3f'%amp(u0))
# single failure: one motor reads 0 or 1 whatever is commanded
for cap in (.4,.5,1.):
  for f in (0,1):
    b=(0,)
    for m in range(4):
      for y in (-cap,0,cap):
        for t in np.linspace(.2,1,9):
          for r,p in itertools.product(g,g):
            u=mix(r,p,y,t,max(t,t*.5+H*.5)); u[m]=f; a=abs(amp(u))
            if a>b[0]: b=(a,m,y,t,r,p,u.round(2))
    print('FAIL cap',cap,'stuck',f,'amp %.3f M %.1f'%(b[0],b[0]*M),b[1:])
