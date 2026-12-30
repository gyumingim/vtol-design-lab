import sys; import os; sys.path.insert(0,next(p for p in (r'C:/Users/a3162/vtol_cad/body/concept_thin/cad/body',r'C:/Users/a3162/Documents/GitHub/vtol-design-lab-thin/concept_thin/cad/body') if os.path.isdir(p)))
import legparts as LG; from body_lib import *; from PIL import Image,ImageDraw
W=pathlib.Path(__file__).parent/'v'; W.mkdir(exist_ok=True); L14=lev(1.4); YP=LG.YP
def rast(m,lo,n,h,ss=4,ly=3):      # density per cell, y layers
    R=np.zeros(n,np.float32); Q=np.array([[1,0,0,0],[0,0,1,0],[0,-1,0,0]],float); q=m.transform(Q)   # (x,z,-y)
    for j in range(n[1]):
        for k in range(ly):
            y=lo[1]+h*(j+(k+.5)/ly); im=Image.new('L',(n[0]*ss,n[2]*ss)); d=ImageDraw.Draw(im); P=q.slice(-y).to_polygons()
            A=np.zeros((n[2]*ss,n[0]*ss),np.int8)
            for p in P:
                p=(np.asarray(p)-[lo[0],lo[2]])/h*ss; a=np.sum(p[:,0]*np.roll(p[:,1],-1)-np.roll(p[:,0],-1)*p[:,1]); im=Image.new('1',(n[0]*ss,n[2]*ss)); ImageDraw.Draw(im).polygon([tuple(v-.5) for v in p],fill=1); A+=np.array(im,np.int8)*(1 if a>0 else -1)
            R[:,j,:]+=(A>0).reshape(n[2],ss,n[0],ss).mean((1,3)).T/ly
    return R
def make(tag,i,o,h=2/3):
    y0=YP+(.2 if i else .1); y1=o.get('y1',49.5); bx=lambda a,b,c,d,e=y1,f=y0: box((a,f,c),(b,e,d)); K=IF['keel']['holes']; st=LG.P['pin']['strip']; zs=o.get('z337',71.)
    tub=dict(o.get('tubes',{})); sl=o.get('slot','out'); br=o.get('br',{}); 
    if i==0:
        wedge=lambda x,u,z,a: Manifold.hull_points(np.array([(x+u*dx,y,z+dz) for dx,dz in ((-3,.2),(-3,-a),(0,-a),(a,0),(a,.2)) for y in (y0,y0+o.get('bar',5))],float)); a=o.get('wedge',7)
        q=union([wedge(42,1,49.3,a),wedge(98,-1,49.3,a),bx(26,42,40,61),bx(98,o.get('x1',114),40,61),bx(63.5,76.5,48,60.5),bx(30,110,49.3,59.5,y0+o.get('bar',5))]); s=o.get('seat',46.9); S=[(34.,54.,s),(106.,56.3,s),(70.,54.,s)]; act=[0,1,2]
    else:
        q=union([bx(265.8,279,55,o.get('zt',74)),bx(294,326,60,77.5),bx(320,349,60,82)]); q=q+(bx(270,320,55,o.get('ring',82)) if 'ring' in o else bx(270,300,55,64.6))
        if 'x0' in o: q=q+bx(o['x0'],270,55,o.get('zt',74))
        sa,sb=o.get('sA',44.5),o.get('sB',49.5); S=[(272.,69.,sa),(337.,zs,sb),(300.,73.,47.),(320.,71.6,47.)]; act=[0,1]
    if 'cut' in o: q=q^box((o['cut'][0],0,0),(o['cut'][1],99,99))
    q=q^L14
    if i: k=LG.P['pin']; q=q-cyl((k['x'],0,k['z']),(k['x'],90,k['z']),k['clear'])-cyl((310,0,73.73),(310,36.7,73.73),14.6)-box((275.7,0,40),(342.3,YP+3,84.5))
    for x,z,ys in S: q=q-cyl((x,0,z),(x,90,z),3.4)-(cyl((x,ys,z),(x,90,z),6.6) if ys<y1-.1 else Manifold())
    yf=lambda x: YP+2.8 if i and x>275.7 else YP
    ME=[]
    for x,(od,l) in tub.items(): z=next(s[1] for s in S if s[0]==x); q=q-cyl((x,0,z),(x,yf(x)+l+.2,z),od+.2); ME.append((3,cyl((x,yf(x),z),(x,yf(x)+l,z),od)))
    for x,(od,ya,yb_) in o.get('bore',{}).items(): z=next(s[1] for s in S if s[0]==x); q=q-cyl((x,0,z),(x,yb_,z),od)
    BB=[]; INS=[]
    for x,(od,ya,yb_) in o.get('studs',{}).items(): z=next(s[1] for s in S if s[0]==x); q=q-cyl((x,0,z),(x,yb_,z),od+.3); ME.append((3,cyl((x,ya,z),(x,yb_,z),od)))
    for xb in LG.bolts(i):
        t=LG.BO['seat'][f'{xb:g}']+20+(o.get('dz',0))+(o.get('dz2',0) if xb==344 else 0); zn=t-3.4; w=3.6; q=q-cyl((xb,41,0),(xb,41,t+.6),4.5); b=dict(x=xb,zn=zn)
        if 'ins' in o:      # threaded brass insert OD, from the block bottom up to the bolt tip
            zb=o['ins'][1][xb]; b=dict(x=xb,zn=zn,ins=1); INS.append((xb,o['ins'][0],zb,t))
        elif xb in br:      # bracket: (x0,x1, t, ytip, ztop)
            a0,a1,tk,yt,zt=br[xb]; yb=yf(337. if xb==344 else xb)+.0; ho=box((a0,yb,zn-tk),(a1,yt,zn)); ve=box((a0,yb,zn-tk),(a1,yb+tk,zt)); xs=337. if xb==344 else xb; zsw=next(s[1] for s in S if s[0]==xs)
            if xb==344: ve=ve-box((339.6,0,zn),(360,60,99))
            m=(ho+ve)^L14; ME.append((4,m-cyl((xb,41,0),(xb,41,99),4.5))); q=q-(ho+ve)-box((xb-w,0,zn),(xb+w,41+4.3,t+.2)); q=q-(box((334.2,0,zn-.01),(360,yt+.2,71)) if xb==344 else box((268.2,0,zn),(275.8,45.5,69))); b['br']=1
        else:
            if 'wash' in o: wx,wy,wt=o['wash']; m=box((xb-wx/2,41-4.2,zn-wt),(xb+wx/2,min(41-4.2+wy,y1),zn)); ME.append((4,m-cyl((xb,41,0),(xb,41,99),4.5))); q=q-box((xb-wx/2-.1,41-4.3,zn-wt),(xb+wx/2+.1,90,zn)); b['br']=1
            q=q-box((xb-w,41-w/np.cos(np.pi/6),zn),(xb+w,90,t))
        BB.append(b)
    q=max(q.decompose(),key=lambda d:d.volume()); b=np.array(q.bounding_box()); lo=np.array([b[0]-h,YP,b[2]-2*h]); hi=b[3:]+[h,3.2,2*h]; n=tuple(np.ceil((hi-lo)/h).astype(int)); R=rast(q,lo,n,h); M=np.zeros(n,np.int8); R[R<.05]=0; M[R>0]=1
    X,Y,Z=np.meshgrid(*[lo[k]+h*(np.arange(n[k])+.5) for k in range(3)],indexing='ij')
    for mt,m in ME: r=rast(m,lo,n,h,4,3); M[(r>.5)]=mt
    for xb,od,za,zb in INS: k=(np.hypot(X-xb,Y-41)<od/2)&(np.hypot(X-xb,Y-41)>1.9)&(Z>za)&(Z<zb)&(M<2); M[k]=5; R[k]=1
    if o.get('fill'):
        for xb in LG.bolts(i): t=LG.BO['seat'][f'{xb:g}']+20; k=(xb not in br)&(np.abs(X-xb)<3.6)&(Y>41-3.6/np.cos(np.pi/6))&(Y<y1)&(Z>t-3.4)&(Z<t)&(np.hypot(X-xb,Y-41)>2.25)&(M<2); R[k]=1; M[k]=5
    SS=[]
    for j in act:
        x,z,ys=S[j]; r=np.hypot(X-x,Z-z); ro=tub[x][0]/2 if x in tub else o['studs'][x][0]/2 if x in o.get('studs',{}) else 1.75; k=(r<1.75)&(Y<ys+3); M[k]=2; M[(r<2.85)&(Y>ys)&(Y<ys+3)]=2; SS.append(dict(x=x,z=z,ys=ys,r=1.5,ro=ro,y0=yf(x),tl=tub.get(x,(0,30 if x in o.get('studs',{}) else 0))[1]))
        # cells between the 3.4 hole and the shaft: fill so contact exists
        g=(r>=1.75)&(r<1.75+h)&(M==0)&(Y<ys)&(Y>yf(x)); 
    M=np.where((M==1)&(R<=.05),0,M)
    xf=[float(b[0]),275.7,275.71,342.3,342.31,float(b[3])] if i else [0,200]; y_=[YP,YP,YP+2.8,YP+2.8,YP+2.8,YP+2.8] if i else [YP,YP]
    g=q.volume()*RHO; meta=dict(screws=SS,bolts=BB,E=dict(screw=200000*(3/3.5)**4,tube=o.get('Et',72000.),br=o.get('Eb',200000.),fill=100000. if 'ins' in o else 2700.),yf=[xf,y_],face_x1=342.3 if i else 999.,note=f'{tag} PLA {g:.1f} g, metal '+' '.join(f'{m.volume()*(7.85e-3 if (o.get("Eb",2e5)>1e5 if t==4 else o.get("Et",72e3)>1e5) else 2.7e-3):.1f}' for t,m in ME)); np.savez_compressed(W/f'{tag}.npz',M=M,R=R,lo=lo,h=h,meta=json.dumps(meta)); print(tag,n,meta['note'],[ (v,int((M==v).sum())) for v in range(1,5)],flush=True); save_(tag,q)
def save_(t,m): q=m.to_mesh64(); np.savez_compressed(W/f'{t}_cad.npz',v=q.vert_properties[:,:3],f=q.tri_verts)
al={272.:(5,12),337.:(5,12)}
ST=dict(Et=200000.)
P2={344.:(327,348.4,3,47.3,76)}; P1={272.:(260.2,275.6,3,47.5,74)}
V={ 'S1':(1,dict(ring=82,zt=80,x0=260,y1=50,cut=(260,341),sA=44.5,sB=49.5,tubes={272.:(6,12)},studs={337.:(5,38.3,49.5)},br=P2,fill=1,dz2=.3,**ST)),
 'S2':(1,dict(ring=82,zt=80,x0=259.4,y1=50,cut=(259.4,341),sA=44.5,sB=49.5,dz=.3,dz2=0,studs={272.:(5,35.5,44.5),337.:(5,38.3,49.5)},br={**P1,**P2},**ST)),
 'R9':(1,dict(y1=50,sA=49.5,tubes={272.:(5,17)},bore={272.:(8,0,35.5)},ring=82,zt=80,x0=260,cut=(260,341),sB=49.5,studs={337.:(5,38.3,49.5)},br={344.:(327,348.4,3,47.3,76)},fill=1,dz2=.3,**ST)),
 'R10':(1,dict(y1=50,sA=44.5,tubes={272.:(6,12)},ring=82,zt=80,x0=260,cut=(260,341),sB=49.5,studs={337.:(5,38.3,49.5)},br={344.:(327,348.4,3,47.3,76)},fill=1,dz2=.3,**ST)),
 'R11':(1,dict(y1=50,sA=49.5,tubes={272.:(6,17)},ring=82,zt=80,x0=260,cut=(260,341),sB=49.5,studs={337.:(5,38.3,49.5)},br={344.:(327,348.4,3,47.3,76)},fill=1,dz2=.3,**ST)),
 'R8':(1,dict(ring=82,zt=80,x0=260,y1=50,cut=(260,341),sA=44.5,sB=49.5,tubes={272.:(5,12)},studs={337.:(5,38.3,49.5)},br={344.:(327,348.4,3,47.3,76)},fill=1,dz2=.3,**ST)),
 'F7':(0,dict(bar=14,wedge=7,x1=116,tubes={34.:(5,14),106.:(5,14)},fill=1,**ST)),
 'R7':(1,dict(ring=82,zt=80,x0=260,y1=52,sA=44.5,sB=49.5,tubes={272.:(5,12),337.:(5,14)},fill=1,**ST)),
 'R6':(1,dict(ring=82,zt=80,x0=260,y1=52,sA=44.5,sB=49.5,tubes={272.:(5,12),337.:(5,14)},ins=(5.8,{272.:60.2,344.:64.9}),**ST)),
 'F6':(0,dict(bar=12,wedge=7,tubes={34.:(5,14),106.:(5,14)},ins=(5.8,{34.:45.,106.:46.}),**ST)),
 'R5':(1,dict(ring=82,zt=80,x0=259.4,cut=(259.4,341),dz=.3,br={272.:(260.2,275.6,3,47.5,74),344.:(320.,348.6,3,47.5,76)},studs={272.:(5,35.5,44.5),337.:(5,38.3,49.5)})),
 'R3':(1,dict(ring=82,zt=80,y1=52,z337=69.8,sB=52,sA=47,tubes={272.:(6,14),337.:(6,14)},fill=1,**ST)),
 'R4':(1,dict(ring=82,zt=80,y1=49.5,z337=71,sB=49.5,sA=44.5,tubes={272.:(6,12),337.:(6,14)},fill=1,**ST)),
 'F3':(0,dict(bar=12,wedge=7,tubes={34.:(6,14),106.:(6,14)},fill=1,seat=46.9,**ST)),
 'R0':(1,dict(tubes=al)),
 'R1':(1,dict(ring=82,zt=80,y1=52,z337=69.8,sB=52,sA=47,tubes={272.:(6,14),337.:(6,14)},Et=200000.,wash=(10,12,1.5))),
 'R2':(1,dict(ring=82,zt=80,x0=260,z337=71,br={272.:(260.2,275.6,3,47.5,74),344.:(331,348.6,2,47.5,75)})),
 'F0':(0,dict(tubes={34.:(5,12),106.:(5,12)})),
 'F1':(0,dict(bar=12,wedge=7,tubes={34.:(6,14),106.:(6,14)},Et=200000.,wash=(10,12,1.5),seat=46.9))}
if __name__=='__main__':
    H_=float(os.environ.get('HH','.6666667'))
    for t in sys.argv[1:] or V: make(t,*V[t],h=H_)
