import json,numpy as np
from manifold3d import Manifold,Mesh64,set_circular_segments
set_circular_segments(256)
B='C:/Users/a3162/Documents/GitHub/vtol-design-lab-thin/concept_thin/cad/body/'
Q=json.load(open(B+'params.json',encoding='utf8'))['legs']['hoop']
def cyl(u,a,b,d,t):
    z=u; x=np.cross(t,z); x/=np.linalg.norm(x); y=np.cross(z,x); return Manifold.cylinder(b-a,d/2,d/2).transform(np.c_[x,y,z,u*a])
for i,c in enumerate('FR'):
    C=np.array([Q['bar_x'][i],Q['bar_y'],Q['bar_z'][i]]); F=np.array(Q['foot'][i]); u=(F-C)/np.linalg.norm(F-C); t=np.array([0,1.,0])
    d=np.load(B+f'out/B9{c}.npz'); m=Manifold(Mesh64((d['v']-C).astype(float),d['f'].astype(np.uint64)))
    for tube in (20.,19.9):
      r=[]
      for a,b in((13,24),(13,17),(17,21),(21,24),(24,50),(13,50)):
        ring=cyl(u,a,b,23.,t)-cyl(u,a-1,b+1,tube,t); r.append(round((ring-m).volume()))
      print('B9'+c,'tube',tube,dict(zip(('13-24','13-17','17-21','21-24','24-50','all'),r)),'g@1.14',round(r[-1]*1.14e-3,2),'pocket g',round(r[0]*1.14e-3,2))
    # what is just behind the tube end: PLA under wall s 11-13, and open core
    for a,b in((11,12),(12,13)):
        w=cyl(u,a,b,20.,t)-cyl(u,a-1,b+1,18.,t); k=cyl(u,a,b,18.,t); bar=cyl(t,-70,20,20.,u); print('  behind end s',a,b,'wall ring solid %',round(100*(w^m).volume()/w.volume()),'core solid %',round(100*(k^m).volume()/k.volume()),'in bar %',round(100*(w^bar).volume()/w.volume()))
    # hole direction
    e=[]
    for f in range(0,360,3):
        x=np.cross(t,u); x/=np.linalg.norm(x); y=np.cross(u,x); dd=np.cos(np.radians(f))*x+np.sin(np.radians(f))*y; p=u*24+dd*13; s=Manifold.sphere(.3).translate(p); 
        if (s^m).volume()<.02: e.append((f,dd.round(2).tolist()))
    print('  hole dirs',e[:4])
