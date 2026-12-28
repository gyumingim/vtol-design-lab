import pickle,numpy as np,trimesh,sys,shapely; from shapely.ops import polygonize; sys.path.insert(0,'repo/concept_thin/cad/a'); import ezl
J='C:/Users/a3162/Documents/GitHub/vtol-design-lab-thin/concept_thin/cad/joints/'
def load(n): p=pickle.load(open(J+f'out/{n}.pkl','rb')); R,o=np.array(p['R']),np.array(p['off']); m=trimesh.load(J+f'stl/{n}.stl'); m.vertices=(m.vertices-o)@R; return m,p
TZ=np.load('repo/concept_thin/cad/a/tubez.npy'); tz=lambda x:np.interp(x,TZ[:,0],TZ[:,1]); OS=np.load('repo/concept_thin/cad/a/osp.npy')
def bore(m,pts,ax,nm,rmax=20):       # radial distance by rays from axis pts, perpendicular to ax
    ax=np.array(ax,float)/np.linalg.norm(ax); u=np.cross(ax,[.3,.5,.8]); u/=np.linalg.norm(u); v=np.cross(ax,u); t=np.linspace(0,2*np.pi,72,endpoint=False); D=np.outer(np.cos(t),u)+np.outer(np.sin(t),v)
    for p in pts:
        O=np.tile(p,(72,1)); loc,ir,_=m.ray.intersects_location(O,D,multiple_hits=True); d=np.full(72,np.inf); np.minimum.at(d,ir,np.linalg.norm(loc-O[ir],axis=1)); g=d[d<rmax]; print(f'  {nm} at {np.round(p,1)} dia med {2*np.median(g):.2f} min {2*g.min():.2f} covered {len(g)}/72 within .3: {(np.abs(d-np.median(g))<.15).sum()}')
c6,p6=load('C6_R'); c6l,_=load('C6_L'); TM=np.array(p6['meta']['TM']); pan=lambda x,v,w:TM[:,:3]@np.array([x,v,w],float)+TM[:,3]
print('C6 mirror check',np.abs(np.sort(c6.bounds.ravel())-np.sort((c6l.bounds*[1,-1,1]).ravel())).max(),'vol',c6.volume,c6l.volume)
bore(c6,[[x,.01,tz(x)] for x in(840,870,890)],[1,0,-.03],'tail tube'); bore(c6,[pan(910,0,w) for w in(10,25,40,46)],TM[:,2],'sleeve bore')
def sec(m,x):
    s=trimesh.intersections.mesh_plane(m,[1.,0,0],[x,0,0]); L=shapely.union_all(shapely.set_precision(shapely.linestrings(s[:,:,1:]),1e-4)); P=[q for q in polygonize(L)]; return P
for f,xs in(('FRONT',(902.65,903.2,903.75)),('REAR',(915.85,916.4,916.95))):
    pl=ezl.plate(J+f'step/TAIL_GUSSET_{f}_carbon1.dxf'); ph=pl&shapely.box(0.02,0,100,200)
    for x in xs:
        inside=[q for q in sec(c6,x) if c6.contains([[x,q.representative_point().x,q.representative_point().y]])[0]]; mat=shapely.union_all(inside); print(f,x,'plate area',round(pl.area,1),'overlap plate/PLA',round((ph&mat).area,2),'min gap to PLA in plane',round(ph.distance(mat),2),'top slot open above',round(max([0]+[q.bounds[3] for q in inside if q.intersects(shapely.box(0.5,0,40,200))]),1))
for q in(902.4,902.55,902.65,903.75,903.85,915.75,915.85,916.95,917.05): print('  slot edge x',q,'solid at (5,68)&(20,75)',c6.contains([[q,5,66],[q,17.5,68]]))
print('plate top vs skin'); 
c45,_=load('C45'); bore(c45,[[x,0,tz(x)] for x in(240,262,310,325)],[1,0,-.03],'C45 tube'); 
o,_=load('C3O_R'); i,_=load('C3I_R'); ospt=lambda y:[np.interp(y,OS[:,0],OS[:,1]),y,np.interp(y,OS[:,0],OS[:,2])]
sx=(OS[-1]-OS[0])[[1,0,2]]; bore(o,[ospt(y) for y in(393,403,410.5)],sx,'outer spar C3O'); bore(i,[ospt(y) for y in(357,372,389)],sx,'outer spar C3I'); bore(o,[[207,y,73.5] for y in(393,403,410.5)],[0,1,0],'inner spar C3O'); bore(i,[[207,y,73.5] for y in(357,372,389)],[0,1,0],'inner spar C3I')
for a,b,nm in((c6,None,'C6'),(c45,None,'C45')): pass
h,_=load('C3H_R'); print('hatch vs C3I overlap verts',i.contains(h.vertices[::7]).sum(),o.contains(h.vertices[::7]).sum())
