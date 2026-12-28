import numpy as np, math
def sec(H,phi,sl=None):
    P=[]
    for D,d in [(25,23)]+([sl] if sl else []):
        r=(D+d)/4;t=(D-d)/2;a=math.asin(H/2/r);th=np.linspace(a,2*np.pi-a,20001);P.append((r*np.cos(th),r*np.sin(th),np.full(len(th),(2*np.pi-2*a)/len(th)*r*t)))
    y,z,w=[np.concatenate(q) for q in zip(*P)];A=w.sum();yc=(w*y).sum()/A;return A,yc,(w*(y-yc)**2).sum(),(w*z*z).sum()
def sf(H,L,My,Mz,T,V,sl=None,Rn=None):
    A,yc,Iz,Iy=sec(H,0,sl);Ro=(sl[0] if sl else 25)/2;ye=math.sqrt(Ro**2-H*H/4);s=abs(Mz)*1e3*(ye+abs(yc))/Iz+abs(My)*1e3*(H/2)/Iy
    k=1+4.8*H/L;J=np.pi/2*(12.5**4-11.5**4+((sl[0]/2)**4-(sl[1]/2)**4 if sl else 0));tau=T*1e3*Ro/J+2*V/A;return round(s,1),round(k,2),round(200/(k*s+4*5.8/3*tau),2),round(200/(5.8*s+4*5.8/3*tau),2)
for nm,d,Mh36,Mh72 in(('front -95',.115,14.8,40.2),('rear 500',.125,15.7,31.5)):
    hub=.347 if nm[0]=='f' else .318; j=.145 if nm[0]=='f' else .133
    f=lambda x:(.2437*x+.0365*max(x-.075,0)+.082*max(x-(hub-j),0)+.113*(x+.03)**2/2); r=f(d)/f(hub); print(nm,'share of hub moment',round(r,3))
    for H,L in((6,16),(7,16),(6,14),(9,9)):
        print(H,L,'side',sf(H,L,0,50*d,2.55,50),'diag',sf(H,L,35.4*d,35.4*d,1.8,50),'land3.6',sf(H,L,Mh36*r,Mh36*r*.1,.3,40),'land7.2+twist',sf(H,L,Mh72*r,Mh72*r*.13,.6,90),'thrust 45.5',sf(H,L,45.5*d,.95,0,45.5))
A=.318
for nm,c in(('side hand',(0,50*A,2.55,50)),('diag',(35.4*A,35.4*A,1.8,50)),('landing 7.2 front 40.2',(40.2,5.2,.6,90))):
    print('slot185',nm,'with sleeve',sf(7,22,*c,sl=(28,26)),'no sleeve/glue lost',sf(7,22,*c))
# sleeve glue
I=lambda D,d:np.pi/64*(D**4-d**4)
for M in(15.9,40.2):
    f=I(28,26)/(I(28,26)+I(25,23)); s=f*M*1e3*13.5/I(28,26); avg=s*1/28
    for G in(400,1000):
        lam=math.sqrt(G/.5*(1/62e3+1/62e3)); print('sleeve M',M,'edge line load N/mm',round(s,1),'avg MPa',round(avg,2),'peak',round(lam*s/math.tanh(lam*28),2),'G',G)
