"""plate / slot / bore fit from the real STL + DXF."""
import pickle,numpy as np,trimesh,ezdxf,shapely,json; from shapely.ops import polygonize; from ezdxf import path as ep
def load(n):
    p=pickle.load(open(n+'.pkl','rb')); m=trimesh.load(n+'.stl'); m.vertices=(m.vertices-np.array(p['off']))@np.array(p['R']); return m,p
R,p=load('C6_R'); L,_=load('C6_L'); TM=np.array(p['meta']['TM']); print('bounds R',R.bounds.round(2).tolist(),'L',L.bounds.round(2).tolist())
def sec(m,o,n,T):
    s=trimesh.intersections.mesh_plane(m,n,o); q=(s-o)@T.T; pol=list(polygonize(shapely.union_all(shapely.set_precision(shapely.linestrings(q),2e-4))))
    out=[]
    for a in pol:
        r=a.representative_point(); y0,y1=q[:,0,1],q[:,1,1]; k=(y0>r.y)!=(y1>r.y); xi=q[k,0,0]+(r.y-y0[k])/(y1[k]-y0[k])*(q[k,1,0]-q[k,0,0])
        if (xi>r.x).sum()%2: out.append(a)
    return shapely.union_all(out)
YZ=np.array([[0,1.,0],[0,0,1.]])
def dxf(f):
    d=ezdxf.readfile(f); P=[]; print(f,{(e.dxftype(),e.dxf.layer) for e in d.modelspace()},'units',d.header.get('$INSUNITS'))
    LN=[]
    for e in d.modelspace():
        a=np.array([(v.x,v.y) for v in ep.make_path(e).flattening(.01)])
        if e.dxftype()=='LINE': LN.append(shapely.LineString(a))
        else: P.append(shapely.Polygon(a))
    g=list(polygonize(shapely.union_all(shapely.set_precision(LN,1e-3)))); print('  lines',len(LN),'closed loops',len(g),'dangling ends',len([1 for c,n in __import__('collections').Counter([tuple(np.round(p,3)+0.) for l in LN for p in l.coords]).items() if n!=2])); P+=g
    P.sort(key=lambda a:-a.area); o=P[0]
    for h in P[1:]: o=o-h
    print('  size',np.round(o.bounds,2),'area',round(o.area,1),'holes',[(np.round(h.centroid.coords[0],2).tolist(),round(2*(h.area/np.pi)**.5,2)) for h in P[1:]],'valid',o.is_valid,'sym diff',round(o.symmetric_difference(shapely.affinity.scale(o,-1,1,origin=(0,0))).area,2)); return o
import shapely.affinity
out={}
for f,xs in(('FRONT',np.arange(899.8,903.4,.25)),('REAR',np.arange(916.3,919.9,.25))):
    o=dxf(f'TAIL_GUSSET_{f}_carbon1.dxf'); h=o&shapely.box(.0,0,100,200); out[f]=np.array(o.exterior.coords).tolist()
    for x in xs:
        S=sec(R,np.array([x,0,0]),[1.,0,0],YZ); Lm=sec(L,np.array([x,0,0]),[1.,0,0],YZ); ov=(h&S).area; ov2=((o&shapely.box(-100,0,0,200))&Lm).area
        print('  x',round(x,2),'PLA area',round(S.area,1),'plate over PLA R',round(ov,1),'L',round(ov2,1),'gap',round(h.distance(S),2) if ov==0 else '')
    # fine slot edges
    X=np.arange(xs[0],xs[-1],.02); q=sec(R,np.array([0,17.5,0]),[0,1.,0],np.array([[1.,0,0],[0,0,1.]])); e=np.array([q.contains(shapely.Point(x,69.)) for x in X]); print('  slot open x',X[~e].min().round(2),X[~e].max().round(2),flush=True)
    S=sec(R,np.array([X[~e].mean(),0,0]),[1.,0,0],YZ); Sl=sec(L,np.array([X[~e].mean(),0,0]),[1.,0,0],YZ)
    up=shapely.union_all([shapely.affinity.translate(h,0,dz) for dz in np.arange(0,40,.5)]); print('  insertion from above: overlap with PLA',round((up&S).area,2))
    # skin over/below plate top
    B=sec(R,np.array([X[~e].min()-.3,0,0]),[1.,0,0],YZ); print('  plate outside block outline (just ahead of slot) mm2',round((h-B.buffer(0).convex_hull).area,2),'glue face against PLA front',round((h&B).area,1),'rear',round((h&sec(R,np.array([X[~e].max()+.3,0,0]),[1.,0,0],YZ)).area,1))
def bore(m,P0,ax,nm,rmax=18):
    ax=np.array(ax)/np.linalg.norm(ax); u=np.cross(ax,[.3,.5,.8]); u/=np.linalg.norm(u); v=np.cross(ax,u); t=np.linspace(0,2*np.pi,90,endpoint=False); D=np.outer(np.cos(t),u)+np.outer(np.sin(t),v)
    S=sec(m,np.array(P0,float),ax,np.array([u,v])); d=np.array([S.boundary.intersection(shapely.LineString([(1e-6,0),(60*np.cos(a),60*np.sin(a))])).distance(shapely.Point(0,0)) if S.boundary.intersects(shapely.LineString([(1e-6,0),(60*np.cos(a),60*np.sin(a))])) else np.inf for a in t]); k=d<rmax; g=np.abs(d-np.median(d[k]))<.3; print(' ',nm,np.round(P0,1),'dia',round(2*np.median(d[k]),2),'min',round(2*d[k].min(),2),'wall within .3 on',g.sum(),'/90')
pan=lambda x,v,w:TM[:,:3]@np.array([x,v,w],float)+TM[:,3]
for w in(8,12,16,25,35,44,47): bore(R,pan(910,0,w),TM[:,2],f'sleeve w{w}')
tz=lambda x:77-25/673*(x-222)
for x in(836,850,870,890,894): bore(R,np.array([x,.01,tz(x)]),[.9993,0,-.0371],'tube')
a,b=np.array([947.4,.01,57.7]),np.array([985.,.01,0]); [bore(R,a+(b-a)*q,b-a,'skid') for q in(.05,.15,.3)]
bore(R,np.array([962,4,60.]),[0,1.,0],'dowel'); bore(R,pan(880,0,40),TM[:,2],'pin4'); bore(R,pan(910,12,16),TM[:,1],'screw head side',8); bore(R,pan(910,-10,16),TM[:,1],'screw ins side',8)
json.dump(out,open('plates.json','w'))
