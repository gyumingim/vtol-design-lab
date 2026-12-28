import numpy as np
from manifold3d import Manifold,Mesh64
B='C:/Users/a3162/Documents/GitHub/vtol-design-lab-thin/concept_thin/cad/body/out/'
def ld(n): d=np.load(B+n+'.npz'); return Manifold(Mesh64(d['v'].astype(float),d['f'].astype(np.uint64)))
M={n:ld(n) for n in ('B1','B2','B3','HA','HB','CR','CF','ref_C45','B7F','B7R','B8F','B8R')}
for n,m in M.items(): print(n,np.round(m.bounding_box(),1).tolist(),round(m.volume()*1.24e-3,1),'g')
mir=lambda m:m.mirror([0,1,0])
for a in ('B1','B2','B3','HA','HB','CR'):
    for b in ('ref_C45','B7F','B7R','B8F','B8R'):
        g=[]
        for s,mm in (('',M[b]),('_L',mir(M[b]))):
            g.append((s,round(M[a].min_gap(mm,6.),2),round((M[a]^mm).volume(),2)))
        if min(q[1] for q in g)<6: print(a,b,'min gap, overlap mm3',g,flush=True)
