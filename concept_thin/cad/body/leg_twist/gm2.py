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
CSS=[['both 310',[0,1],None,[310.,310.]],['inner only 310',[0],None,[310.]],['outer only 310',[1],None,[310.]],['landing 143+133',[0,1],None,[133.,143.]],['push up 310',[],'up',310.]]
def Tfoot(t,xb,zb,zs,yo,yi,zplate,h=.5,tb=3.,lx=(-14,14),bx=(-14,14),thin=None,zt=None,xs=None,ybase=(19.1,49.1),head=None):      # T bar 30x30x3: base under the plate edge, leg on the outer face yo, inner face yi
    xs=xb if xs is None else xs; zt=zt or zs+6.5; ex=max(-lx[0],-bx[0],lx[1],bx[1])+3; lo,n,(X,Y,Z)=grid((xb-ex,17,zb-1,xb+ex,52,zt+6),h); M=np.zeros(n,np.int8); yl=yo+.1
    M[(X>xb+bx[0])&(X<xb+bx[1])&(Y>ybase[0])&(Y<ybase[1])&(Z>zb)&(Z<zb+tb)]=4
    if thin: M[(M==4)&(Y<28.4)&(Z>thin)]=0
    M[(X>xb+lx[0])&(X<xb+lx[1])&(Y>yl)&(Y<yl+3)&(Z>=zb+tb)&(Z<zt)]=4; M[(Y<yo)&(Y>yi)&(Z>zplate)]=5
    for y in (24.,41.): M[(np.hypot(X-xb,Y-y)<1.5)&(M==4)&(Z<zb+tb+.1)]=0
    if head: M[(np.hypot(X-head[0],Z-head[1])<3.3)&(M==4)]=0; M[(np.hypot(X-head[0],Z-head[1])<1.7)&(M==5)]=0
    r=np.hypot(X-xs,Z-zs); ys=yl+3; M[(r<1.5)&(Y<ys+2.5)&(Y>yi-2.5)]=2; M[(r<2.75)&(Y>ys)&(Y<ys+2.5)]=2; M[(r<2.75)&(Y<yi)&(Y>yi-2.5)]=2
    b=[dict(x=xb,y=y,r=1.5,zn=zb+tb,tap=1) for y in (24.,41.)]; np.savez_compressed(f'{W}/{t}.npz',M=M,R=np.where(M>0,1.,0),lo=lo,h=h,meta=json.dumps(dict(screws=[dict(x=xs,z=zs,ys=ys,r=1.5,ro=1.5,y0=yi,tl=0,yn=yi)],bolts=b,single=1,cs=CSS,E=dict(screw=2e5,tube=2e5,br=69000.,fill=5e4),yf=[[0,999],[0,0]],face_x1=-1.,fixb=[[0,-9,xb-ex+.6,0,99,0,99],[0,xb+ex-.6,999,0,99,0,99]],note=t)))
def Lblk(t,h=.5,x0=322.,x1=344.6,xi=334.6,yb=35.5,y1=46.,zb=63.8,zt=75.8,xs=329.5,zs=71.5,xb=339.6,yi=19.):
    lo,n,(X,Y,Z)=grid((309,17.,62.8,347,51,80),h); M=np.zeros(n,np.int8); top=np.interp(X,[309,335,x1],[zt,zt,74.]); M[(X>x0)&(X<x1)&(Y>yb)&(Y<y1)&(Z>zb)&(Z<top)]=4; M[(X>xi)&(X<x1)&(Y>yi)&(Y<yb+.3)&(Z>zb)&(Z<73.8)]=4
    M[(np.hypot(X,1)>0)&(X<334)&(Y>28.2)&(Y<35.3)&(Z>np.where(X>320,66.8,65.6))&(Z<np.interp(X,[309,322,334],[79.8,77.1,74.5]))]=5
    for y in (24.,41.): M[(np.hypot(X-xb,Y-y)<1.5)&(M==4)&(Z<72.5)]=0
    M[(M==4)&(Y<yb)&(X<334.6)]=0; M[(X>x0)&(X<334)&(Y>28.6)&(Y<yb)&(Z>zb)&(Z<66.8)]=4      # lip under the plate edge
    r=np.hypot(X-xs,Z-zs); M[(r<2.)&(Y<y1+3)&(Y>25.7)]=2; M[(r<3.5)&(Y>y1)&(Y<y1+3)]=2; M[(r<3.5)&(Y<28.2)&(Y>25.7)]=2
    b=[dict(x=xb,y=y,r=1.5,zn=72.,tap=1) for y in (24.,41.)]; np.savez_compressed(f'{W}/{t}.npz',M=M,R=np.where(M>0,1.,0),lo=lo,h=h,meta=json.dumps(dict(screws=[dict(x=xs,z=zs,ys=y1,r=2.,ro=2.,y0=28.2,tl=0,yn=28.2)],bolts=b,single=1,cs=CSS,E=dict(screw=2e5,tube=2e5,br=69000.,fill=5e4),yf=[[0,999],[0,0]],face_x1=-1.,fixb=[[0,0,312.01,0,99,0,99]],note=t)))
def Hbar(t,h=.5,yb=35.5,y1=45.5,xb=339.6,xs=329.5,zs=71.5,yi=19.,w=5.):      # milled bar outside the plates: finger under the root pin, one M4 stud, cross arm behind C45 with the two nylon bolts
    lo,n,(X,Y,Z)=grid((276.,17.,60.8,347,51,80.5),h); M=np.zeros(n,np.int8); x1=xb+w
    bot=np.interp(X,[281,300,322],[62.2,62.6,63.8]); top=np.interp(X,[293.5,300,322,336,x1],[66,67,75.5,75.5,74.]); top=np.where(X<293.6,65.9,top)
    M[(X>281)&(X<x1)&(Y>yb)&(Y<y1)&(Z>bot)&(Z<top)]=4; M[(X>xb-w)&(X<x1)&(Y>yi)&(Y<yb+.3)&(Z>63.8)&(Z<73.8)]=4
    M[(X<334)&(Y>28.2)&(Y<35.3)&(Z>np.interp(X,[276,291,300,316,334],[61.6,60.9,63.3,65.6,66.8]))&(Z<np.interp(X,[276,300,322,334],[86,81.6,77.1,74.5]))]=5; M[(np.hypot(X-286,Z-73)<7.2)&(M==5)]=0
    for x,z in ((300,73),(320,71.6)): M[(np.hypot(X-x,Z-z)<3.3)&(M==4)&(Y<yb+2.4)]=0
    M[(np.hypot(X-310,Z-73.73)<7.5)&(M==4)&(Y<yb+1.2)]=0
    for y in (24.,41.): M[(np.hypot(X-xb,Y-y)<1.5)&(M==4)&(Z<72.5)]=0
    r=np.hypot(X-xs,Z-zs); M[(r<2.)&(Y<y1+3)&(Y>25.7)]=2; M[(r<3.5)&(Y>y1)&(Y<y1+3)]=2; M[(r<3.5)&(Y<28.2)&(Y>25.7)]=2
    b=[dict(x=xb,y=y,r=1.5,zn=72.,tap=1) for y in (24.,41.)]; print(t,'bar g',round((M==4).sum()*h**3*2.7e-3,1)); np.savez_compressed(f'{W}/{t}.npz',M=M,R=np.where(M>0,1.,0),lo=lo,h=h,meta=json.dumps(dict(screws=[dict(x=xs,z=zs,ys=y1,r=2.,ro=2.,y0=28.2,tl=0,yn=28.2)],bolts=b,single=1,cs=CSS[:4],E=dict(screw=2e5,tube=2e5,br=69000.,fill=5e4),yf=[[0,999],[0,0]],face_x1=-1.,fixb=[[0,0,278.7,0,99,0,99]],fixz=[[2,283.,289.,0,99,65.6,66.3]],note=t)))
def Lfoot(t,xb,zb,tb,yo,yi,ym,zplate,zs,xs=None,h=.5,lx=(-14,14),bx=(-14,14),zt=None,tl=3.,yb=31.5,y0=26.,d=4.,sd=3.,two=None):      # L foot: crown tb thick under the plate edge, nylon bolt tapped in line with the plate, leg on the outer face
    xs=xb if xs is None else xs; zt=zt or zs+6.5; lo_x=min(xb+min(lx[0],bx[0]),xs)-3; hi_x=max(xb+max(lx[1],bx[1]),xs)+3; lo,n,(X,Y,Z)=grid((lo_x,yi-5.5 if yi-5.5<y0-2 else y0-2,zb-1,hi_x,yo+7.,zt+6),h); M=np.zeros(n,np.int8); yl=yo+.1; ys=yl+tl
    M[(X>xb+bx[0])&(X<xb+bx[1])&(Y>y0)&(Y<ys)&(Z>zb)&(Z<zb+tb)]=4; M[(X>xb+lx[0])&(X<xb+lx[1])&(Y>yl)&(Y<ys)&(Z>=zb+tb)&(Z<zt)]=4; M[(Y<yo)&(Y>yi)&(Z>zplate)]=5
    M[(np.hypot(X-xb,Y-yb)<d/2)&(M==4)&(Z<zb+tb+.1)&(Y<ys)]=0; S=[]
    for x,z in [(xs,zs)]+([two] if two else []):
        r=np.hypot(X-x,Z-z); M[(r<sd/2)&(Y<ys+2.5)&(Y>yi-2.5)]=2; M[(r<sd/2+1.25)&(Y>ys)&(Y<ys+2.5)]=2; M[(r<sd/2+1.25)&(Y<yi)&(Y>yi-2.5)]=2; S.append(dict(x=x,z=z,ys=ys,r=sd/2,ro=sd/2,y0=yi,tl=0,yn=yi))
    cs=[['pull 510',[0],None,[510.]],['landing 300',[0],None,[300.]],['push off 660',[],'off',660.]]
    np.savez_compressed(f'{W}/{t}.npz',M=M,R=np.where(M>0,1.,0),lo=lo,h=h,meta=json.dumps(dict(screws=S,bolts=[dict(x=xb,y=yb,r=d/2,zn=zb+tb,tap=1)],single=1,cs=cs,E=dict(screw=2e5,tube=2e5,br=69000.,fill=5e4),yf=[[0,999],[0,0]],face_x1=-1.,fixb=[[0,-9,lo_x+.6,0,99,0,99],[0,hi_x-.6,999,0,99,0,99]],note=t)))
def allT(h,s):
    Tfoot('T34'+s,34.,44.5,54.,32.5,30.5,47.9,h); Tfoot('T106'+s,106.,47.5,56.3,32.5,30.5,50.8,h); Tfoot('T268'+s,268.,59.,69.,32.5,28.2,62.3,h,lx=(-13,.5),thin=61.4,xs=262.); Lblk('L340'+s,h)
def single(t,xb,zs,zb,zt,yb,yt,zplate,h=.5,w=(-6,4),tp=2.,zlow=None):      # one bolt under one screw. plate from zplate up
    lo,n,(X,Y,Z)=grid((xb-14,yb-tp,zb-1,xb+14,yt+3,zt+4),h); M=np.zeros(n,np.int8); M[(X>xb+w[0])&(X<xb+w[1])&(Y>yb)&(Y<yt)&(Z>zb)&(Z<zt)]=4; M[(Y<yb)&(Z>zplate)]=5; M[(np.hypot(X-xb,Y-41)<2.)&(M==4)&(Z<zs-1.6)]=0
    r=np.hypot(X-xb,Z-zs); M[(r<1.5)&(Y<yt+2.5)]=2; M[(r<2.75)&(Y>yt)&(Y<yt+2.5)]=2
    out(t,M,lo,h,[dict(x=xb,z=zs,ys=yt,r=1.5,ro=1.5,y0=yb-tp,tl=0)],dict(x=xb,zn=min(zs-1.6,zb+5.8),tap=1),[[0,0,999,0,yb-tp+.1,0,99],[1,0,999,0,yb-tp+.1,0,99]])
if __name__=='__main__':
    os.makedirs(W,exist_ok=True)
    for h,s in ((.5,''),(1/3,'h3')): Lfoot('G34'+s,34.,44.,3.,32.5,30.5,31.5,48.,54.,lx=(-12,12),bx=(-12,12),y0=26.5,zt=58.,h=h); Lfoot('G328'+s,328.,62.5,3.,35.5,28.5,31.5,66.,71.9,lx=(-4.5,12),bx=(-12,12),y0=28.5,zt=76.,h=h)
    raise SystemExit; Lfoot('N34',34.,44.,3.,32.5,30.5,31.5,48.,54.,lx=(-12,12),bx=(-12,12),y0=26.5,zt=58.); Lfoot('N328',328.,62.5,3.,35.5,28.5,31.5,66.,71.9,lx=(-4.5,12),bx=(-12,12),y0=28.5,zt=76.); raise SystemExit
    rear344('M344'); rear344('M344a',x2=None,x1=349.); rear344('M344b',thick=1); rear344('M344c',thick=1,x0=333.)
    bar344('N344'); bar344('N344t',thin=5.); bar344('N344h4',h=.4); single('M272h4',272.,69.,60.,76.5,32.7,44.5,61.4,h=.4); single('M34h4',34.,54.,45.3,61.,32.6,46.9,47.9,h=.4)
    single('M272',272.,69.,60.,76.5,32.7,44.5,61.4); single('M34',34.,54.,45.3,61.,32.6,46.9,47.9); single('M106',106.,56.3,47.3,63.,32.6,46.9,50.3)
    for f in sorted(os.listdir(W)):
        if f[0]=='M': d=np.load(f'{W}/{f}'); print(f,d['M'].shape,[(v,int((d['M']==v).sum())) for v in (2,4,5)], 'metal g',round((d['M']==4).sum()*float(d['h'])**3*2.7e-3,1))
