# how far each layer of B9 hangs out past the layer below; and bore/hole/roof checks; and test part == plate part
from geo import *; import json
def mesh(f,nm):
    z=zipfile.ZipFile(B+f); M,C,I=objs(z); ms=z.read('Metadata/model_settings.config').decode()
    for m in re.finditer(r'<object id="(\d+)">(.*?)</object>',ms,re.S):
        if re.search(r'key="name" value="([^"]*)"',m[2])[1]==nm: p,c,_=C[m[1]][0]; v,q=M[(p,c)]; return v,q
def center(v): return v-[*(v.min(0)+v.max(0))[:2]/2,v[:,2].min()]
v,q=mesh('test/시험2_다리하나.3mf','B9F'); v2,q2=mesh('3mf/9_꺾쇠.3mf','B9F'); print('test B9F == plate9 B9F',v.shape==v2.shape and np.abs(center(v)-center(v2)).max(), (q==q2).all() if q.shape==q2.shape else None)
for f,nm in(('3mf/9_꺾쇠.3mf','B9F'),('3mf/9_꺾쇠.3mf','B9R')):
    v,q=mesh(f,nm); v=center(v); m=man(v,q); print(nm,'nonmanifold edges (raw idx)', trimesh.Trimesh(v,q,process=False).is_watertight)
    pv=None
    for zz in np.arange(.1,m.bounding_box()[5]-.05,.2):
        c=m.slice(float(zz))
        if pv is not None:
            d=0; 
            for o in(.45,.7,1.,1.5,2.,2.5,3,4,5):
                if (c-pv.offset(o)).area()>.3: d=o
            if d>=1:
                u=c-pv.offset(.45); print('  z',round(zz+.1,1),'reach >',d,'mm; area',round(u.area(),1),[np.round(np.array(k.bounds()),1).tolist() for k in u.decompose() if k.area()>.5][:4])
        pv=c
