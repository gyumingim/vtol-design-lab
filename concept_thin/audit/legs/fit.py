# fits: M4 nylon vs M3 sleeve, sleeve hole, screw stack, driver access, fill holes, doubler vs CAD, wall of B8 around
from geo import *; import ezdxf
from manifold3d import Mesh64,CrossSection
import manifold3d as m3
m3.set_circular_segments(96)
def cyl(a,b,d):
    a,b=np.array(a,float),np.array(b,float); L=np.linalg.norm(b-a); z=(b-a)/L; x=np.cross([0,1.,0] if abs(z[1])<.9 else [1.,0,0],z); x/=np.linalg.norm(x); return Manifold.cylinder(float(L),d/2,d/2).transform(np.c_[x,np.cross(z,x),z,a])
def ld(n): d=np.load(B+f'out/{n}.npz'); return Manifold(Mesh64(d['v'].astype(float),d['f'].astype(np.uint64)))
P=json.load(open(B+'params.json',encoding='utf8')); BO=P['legs']['bolt']; pin=P['pin']
for c,SC in(('F',[(34,54,46.9),(106,56.3,46.9),(70,54,46.9)]),('R',[(272,69,44.5),(300,73,47.),(320,71.6,47.),(337,71,49.5)])):
    m=ld('B8'+c); print('B8'+c,'bbox',np.round(m.bounding_box(),2))
    for x,z,ys in SC:
        yf=34.5 if c=='R' and x>275.7 else 32.5; s='bush' if x in pin['bush']['x'] else 'plain'
        for dd in(1.0,2.0,2.4,2.5,2.55,2.6,2.7,2.9,3.1,3.3,3.4,3.5,5.0,5.1,5.2,5.3,6.5,6.7):
            pass
        f=lambda dia,y0,y1:(m^cyl((x,y0,z),(x,y1,z),dia)).volume()
        prof=[]
        for y in np.arange(yf+.3,50,1.): 
            r=next((q for q in np.arange(1,4.5,.1) if f(2*q,y,y+.2)>.02),9); prof.append((round(float(y-yf),1),round(2*float(r)-.1,1)))
        ang=[]
        print('  M3',x,z,'free bore dia by depth',prof)
    for xb in BO['seat']:
        X=float(xb)
        if (X<200)!=(c=='F'): continue
        t=BO['seat'][xb]+20
        for tol in(-.4,0,.4):
            b=cyl((X,41,30),(X,41,t+tol),4.0); o=[]
            for x,z,ys in SC:
                if x in pin['bush']['x']: o.append((x,round((b^cyl((x,32.5,z),(x,32.5+(2 if x>275.7 else 0)+12,z),5.)).volume(),2)))
                o.append((x,'screw',round((b^cyl((x,20,z),(x,ys,z),3.)).volume(),2)))
            print('  M4 at',X,'tip z',round(t+tol,1),'overlap with sleeve/screw',[q for q in o if q[-1]>0],'overlap with block',round((b^m).volume(),2))
        print('  hole top in block above tip:',next((round(float(z_),1) for z_ in np.arange(t-3,t+6,.1) if (m^cyl((X,41,z_),(X,41,z_+.1),1.)).volume()>.01),None))
for f in('덧판_핀밖_2.0','옆판'):
    d=ezdxf.readfile(B+f'dxf/{f}.dxf'); C=[(e.dxf.center.x,e.dxf.center.y,2*e.dxf.radius) for e in d.modelspace() if e.dxftype()=='CIRCLE']
    pl=[np.array([(v.dxf.location.x,v.dxf.location.y) for v in e.vertices]) for e in d.modelspace() if e.dxftype()=='POLYLINE']; print(f,'polys',[(len(p),p.min(0).round(2).tolist(),p.max(0).round(2).tolist()) for p in pl])
    import shapely.geometry as sg
    for cx,cy,dd in C:
        D=min(sg.LinearRing(p).distance(sg.Point(cx,cy)) for p in pl)-dd/2; inside=sg.Polygon(pl[0]).contains(sg.Point(cx,cy)); near=min([np.hypot(cx-a,cy-b)-dd/2-e/2 for a,b,e in C if (a,b)!=(cx,cy)]+[99]); print('   hole',round(cx,1),round(cy,1),round(dd,1),'edge ligament',round(D,2),'to next hole',round(near,2),inside)
    if '핀밖' in f:
        q=sg.Polygon(pl[0]); 
        for x in(299.,300.,310.,320.,327.,337.):
            a=q.intersection(sg.LineString([(x,0),(x,200)])); print('   section x',x,'z',[round(v,2) for v in(a.bounds[1],a.bounds[3])],'height',round(a.length,2))
        m=ld('B8R'); s=m.transform(np.array([[1,0,0,0],[0,0,1,0],[0,-1,0,0]],float)); a=CrossSection([pl[0]]).extrude(2.0).transform(np.array([[1,0,0,0],[0,0,-1,34.5],[0,1,0,0]],float)); print('   doubler solid overlap with B8R mm3',round((a^m).volume(),2)); print('   B8R clear if doubler 2.2 thick:',round((CrossSection([pl[0]]).extrude(2.2).transform(np.array([[1,0,0,0],[0,0,-1,34.7],[0,1,0,0]],float))^m).volume(),2),'grown .3:',round((CrossSection([pl[0]]).offset(.3).extrude(2.0).transform(np.array([[1,0,0,0],[0,0,-1,34.5],[0,1,0,0]],float))^m).volume(),2))
