import os,json,numpy as np; W='v'
def grid(b,h): lo=np.array(b[:3],float); n=np.ceil((np.array(b[3:])-lo)/h-1e-6).astype(int); g=[lo[k]+h*(np.arange(n[k])+.5) for k in range(3)]; return lo,n,np.meshgrid(*g,indexing='ij')
def out(t,M,lo,h,S,bolt,fixb,Eb=69000.,**k): np.savez_compressed(f'{W}/{t}.npz',M=M.astype(np.int8),R=np.where(M>0,1.,0),lo=lo,h=h,meta=json.dumps(dict(screws=S,bolts=[bolt],single=1,E=dict(screw=200000.*(3/3.0)**4,tube=2e5,br=Eb,fill=50000.),yf=[[0,999],[0,0]],face_x1=-1.,fixb=fixb,note=t,**k)))
def rear344(t,thick=0,h=.5,x0=330.,x1=354.,x2=350.5,z2=69.,zb=65.5,strip1=356.):
    lo,n,(X,Y,Z)=grid((322,27.8 if thick else 30.3,64,358,51,77.5),h); M=np.zeros(n,np.int8)
    top=np.interp(X,[330,337,344,354],[76,75.4,73.7,71.7]); yb=35.3
    M[(X>x0)&(X<x1)&(Y>yb)&(Y<47.5)&(Z>zb)&(Z<top)]=4
    lowe=np.interp(X,[322,342,356],[64.5,65.5,66.2]); tp=np.interp(X,[322,342,356],[76.3,76.3,73.4]); yi=30.3 if thick else 32.8; M[(Y>yi)&(Y<yb)&(X<strip1)&(Z>lowe)&(Z<tp)]=5
    M[(np.hypot(X-344,Y-41)<2.)&(M==4)]=0; S=[]
    for x,z in ((337.,71.),)+(((x2,z2),) if x2 else ()):
        r=np.hypot(X-x,Z-z); M[(r<1.5)&(Y<47.5+2.5)]=2; M[(r<2.75)&(Y>47.5)&(Y<50)]=2; M[(r<2.75)&(Y<yi)]=2; S.append(dict(x=x,z=z,ys=47.5,r=1.5,ro=1.5,y0=yi,tl=0))
    out(t,M,lo,h,S,dict(x=344.,zn=70.6,tap=1),[[0,0,334.01,0,99,0,99]],headin=yi)
def bar344(t,h=.5,x0=315.,x1=349.5,y1=47.,zb=65.4,zt=75.4,zt1=73.6,thin=0,ystrip=35.3):      # aluminium bar over screws 320 and 337, bolt tapped at 344; carbon as designed (side plate ends 334, strip ends 342)
    lo,n,(X,Y,Z)=grid((311,30.3,63,353,51,78),h); M=np.zeros(n,np.int8); yb=ystrip
    top=np.interp(X,[311,340,x1],[zt,zt,zt1]); M[(X>x0)&(X<x1)&(Y>yb)&(Y<y1)&(Z>zb)&(Z<top)]=4
    if thin: M[(M==4)&(X>324)&(X<333)&(Y>yb+thin)]=0
    lowe=np.interp(X,[311,342],[64.9,65.5]); tp=np.interp(X,[311,322,334,342],[78,77.1,74.5,74.5]); tp=np.where(X>330,76.3,tp)
    M[(Y>32.8)&(Y<yb)&(X<342)&(Z>lowe)&(Z<tp)]=5; M[(Y>30.3)&(Y<32.8)&(X<334)&(Z>lowe)&(Z<tp)]=5
    M[(np.hypot(X-344,Y-41)<2.)&(M==4)]=0; S=[]
    r=np.hypot(X-337,Z-71); M[(r<1.5)&(Y<y1+2.5)&(Y>30.3)]=2; M[(r<2.75)&(Y>y1)&(Y<y1+2.5)]=2; M[(r<2.75)&(Y<32.8)&(Y>30.3)]=2; S.append(dict(x=337.,z=71.,ys=y1,r=1.5,ro=1.5,y0=32.8,tl=0))
    r=np.hypot(X-320,Z-71.6); M[(r<1.5)&(Y<y1+2.5)]=2; M[(r<2.75)&(Y>y1)&(Y<y1+2.5)]=2; S.append(dict(x=320.,z=71.6,ys=y1,r=1.5,ro=1.5,y0=30.3,tl=0))
    out(t,M,lo,h,S,dict(x=344.,zn=71.,tap=1),[[0,0,333.01,0,30.6,0,99],[1,316,324,0,30.6,0,99]],headin=32.8)
def Abar(t,h=.5,free=1,x0=322.9,x1=349.5,xs=(327.,338.),zs=71.,yb=35.3,y1=45.5,zb=65.2):      # 10 x 10 bar, M4 through screws; free=1: carbon held only at x<312 (C45 gives nothing)
    lo,n,(X,Y,Z)=grid((309,27.8,62.5,352.5,50.,80.3),h); M=np.zeros(n,np.int8); top=np.interp(X,[309,340,x1],[75.2,75.2,72.9])
    M[(X>x0)&(X<x1)&(Y>yb)&(Y<y1)&(Z>zb)&(Z<top)]=4; lowe=np.interp(X,[309,342],[64.8,65.5]); tp=np.where(X>330,76.3,np.interp(X,[309,322,334],[79.8,77.1,74.5]))
    M[(Y>32.8)&(Y<yb)&(X<343)&(Z>np.where(X>324,63.6,lowe))&(Z<np.where(X>324,78.6,tp))]=5; M[(Y>30.3)&(Y<32.8)&(X<334)&(Z>lowe)&(Z<np.minimum(tp,np.where(X>330,74.5,99)))]=5; M[(np.hypot(X-344,Y-41)<2.)&(M==4)]=0; S=[]
    for x,yn in zip(xs,(30.3,32.8)):
        r=np.hypot(X-x,Z-zs); M[(r<2.)&(Y<y1+3.)&(Y>yn-2.5)]=2; M[(r<3.5)&(Y>y1)&(Y<y1+3.)]=2; M[(r<3.5)&(Y<yn)&(Y>yn-2.5)]=2; S.append(dict(x=x,z=zs,ys=y1,r=2.,ro=2.,y0=yn,tl=0,yn=yn))
    out(t,M,lo,h,S,dict(x=344.,zn=70.6,tap=1),[[0,0,312.01,0,99,0,99]] if free else [[0,0,333.,0,30.6,0,99]])
def Ablk(t,xb,zs,zb,zt,yi,yf,yb,yt,zplate,w,pocket=None,zn=65.4,h=.5):      # 12 x 12 block, one M3 through screw with a head on the inner plate face yi; pocket = z of a second screw head it must clear
    lo,n,(X,Y,Z)=grid((xb-16,yi-2.,zb-1,xb+16,yt+3,zt+5),h); M=np.zeros(n,np.int8); M[(X>xb+w[0])&(X<xb+w[1])&(Y>yb)&(Y<yt)&(Z>zb)&(Z<zt)]=4; M[(Y<yb)&(Y>yi)&(Z>zplate)]=5; M[(np.hypot(X-xb,Y-41)<2.)&(M==4)&(Z<zn+1)]=0
    if pocket: M[(np.hypot(X-xb,Z-pocket)<3.3)&(M==4)&(Y<yb+3.4)]=0; M[(np.hypot(X-xb,Z-pocket)<1.7)&(M==5)]=0
    r=np.hypot(X-xb,Z-zs); M[(r<1.5)&(Y<yt+2.5)]=2; M[(r<2.75)&(Y>yt)&(Y<yt+2.5)]=2; M[(r<2.75)&(Y<yi)]=2
    out(t,M,lo,h,[dict(x=xb,z=zs,ys=yt,r=1.5,ro=1.5,y0=yi,tl=0,yn=yi)],dict(x=xb,zn=zn,tap=1),[[0,0,xb-15.4,0,99,0,99],[0,xb+15.4,999,0,99,0,99]])
def allA(h,s):
    Abar('A344'+s,h); Abar('A344g'+s,h,free=0); Ablk('A272'+s,272.,78.5,60.,82.5,28.2,0,32.7,44.7,61.4,(-8.4,3.6),pocket=69.,h=h)
    Ablk('A34'+s,34.,54.,45.3,61.,30.5,0,32.6,44.6,47.9,(-6,6),zn=51.4,h=h); Ablk('A106'+s,106.,56.3,47.3,63.,30.5,0,32.6,44.6,50.3,(-6,6),zn=53.4,h=h)
def single(t,xb,zs,zb,zt,yb,yt,zplate,h=.5,w=(-6,4),tp=2.,zlow=None):      # one bolt under one screw. plate from zplate up
    lo,n,(X,Y,Z)=grid((xb-14,yb-tp,zb-1,xb+14,yt+3,zt+4),h); M=np.zeros(n,np.int8); M[(X>xb+w[0])&(X<xb+w[1])&(Y>yb)&(Y<yt)&(Z>zb)&(Z<zt)]=4; M[(Y<yb)&(Z>zplate)]=5; M[(np.hypot(X-xb,Y-41)<2.)&(M==4)&(Z<zs-1.6)]=0
    r=np.hypot(X-xb,Z-zs); M[(r<1.5)&(Y<yt+2.5)]=2; M[(r<2.75)&(Y>yt)&(Y<yt+2.5)]=2
    out(t,M,lo,h,[dict(x=xb,z=zs,ys=yt,r=1.5,ro=1.5,y0=yb-tp,tl=0)],dict(x=xb,zn=min(zs-1.6,zb+5.8),tap=1),[[0,0,999,0,yb-tp+.1,0,99],[1,0,999,0,yb-tp+.1,0,99]])
if __name__=='__main__':
    os.makedirs(W,exist_ok=True); allA(.5,''); allA(.4,'h'); raise SystemExit
    rear344('M344'); rear344('M344a',x2=None,x1=349.); rear344('M344b',thick=1); rear344('M344c',thick=1,x0=333.)
    bar344('N344'); bar344('N344t',thin=5.); bar344('N344h4',h=.4); single('M272h4',272.,69.,60.,76.5,32.7,44.5,61.4,h=.4); single('M34h4',34.,54.,45.3,61.,32.6,46.9,47.9,h=.4)
    single('M272',272.,69.,60.,76.5,32.7,44.5,61.4); single('M34',34.,54.,45.3,61.,32.6,46.9,47.9); single('M106',106.,56.3,47.3,63.,32.6,46.9,50.3)
    for f in sorted(os.listdir(W)):
        if f[0]=='M': d=np.load(f'{W}/{f}'); print(f,d['M'].shape,[(v,int((d['M']==v).sum())) for v in (2,4,5)], 'metal g',round((d['M']==4).sum()*float(d['h'])**3*2.7e-3,1))
