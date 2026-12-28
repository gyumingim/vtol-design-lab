import numpy as np
from scipy.optimize import brentq
SB=5.67e-8; Ta=35.
def hp(v,L,dT): Tf=Ta+dT/2; k=.0262+7e-5*(Tf-27); nu=1.6e-5*(1+.0062*(Tf-27)); f=.664*(v*L/nu)**.5*.89*k/L; n=.59*(9.81*abs(dT)/(273+Tf)*L**3/nu**2*.71)**.25*k/L; return (f**3+n**3)**(1/3)
def esc(P,v,sun,back=.5):   # case 68x25x9; back face counted by `back`; one fifth of the case is shrink-covered ends
    A=.068*.025; Ae=2*.0087*(.068+.025)
    def g(T): d=T-Ta; h=hp(v,.025,d); rad=.85*SB*((T+273)**4-(Ta+273)**4); return P+sun-(A*(1+back)*h+.8*Ae*h)*d-A*1.2*rad-.024*d*.6
    return brentq(g,Ta+.01,400)
print('ESC case, air 35'); 
for v in(.05,2,3,5): print(v,{P:(round(esc(P,v,0)),round(esc(P,v,1.4)),round(esc(P,v,1.4,0.))) for P in(3,5,9,20)})
# mean wash
for T in(17.,18.7): print('disk speed',round((T/(2*1.146*np.pi*.2286**2))**.5,1),'far',round(2*(T/(2*1.146*np.pi*.2286**2))**.5,1))
C=26e-3*700; print('time const s in 3 m/s',round(C/((esc(5,3,0)-35)**-1*5)),'still',round(C/((esc(5,.05,0)-35)**-1*5)),'20 W rise/10 s',round(200/C,1))
# tube
def tube(q,sun,v,D=.025):
    def g(T):
        d=T-Ta; k=.027; nu=1.65e-5; n=.53*(9.81*abs(d)/308*D**3/nu**2*.71)**.25*k/D; Re=v*D/nu; f=(.3+.62*Re**.5*.89/1.13)*k/D if v>.1 else 0; h=max(n,f); return q+sun*1000*D-np.pi*D*(h*d+.88*SB*((T+273)**4-(Ta+273)**4))
    return brentq(g,Ta+.001,200)
R=17.24e-3/1.31*1.05   # ohm/m 16 AWG
for I in(11,15,38.4):
    q=2*(I*1.05)**2*R*1.15
    print('I',I,'W/m',round(q,1),'tube shade/sun black/sun white, still',[round(tube(q,s,0)) for s in(0,.9,.3)],'3 m/s',[round(tube(q,s,3)) for s in(0,.9,.3)],'no wire heat',[round(tube(1e-3,s,0)) for s in(0,.9,.3)],'wire over tube +%.0f'%(q/2/(np.pi*.003*13+.05)))
