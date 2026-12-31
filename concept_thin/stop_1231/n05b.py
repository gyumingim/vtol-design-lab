import sys; sys.argv=sys.argv[:1]
import gfe as g, numpy as np
C={'142_-94':((142,-94),0,(17.4,1.2,-3.6)),'130_94':((130,94),0,(17.8,-2.4,-4.1)),'10.8_-63.4':((10.8,-63.4),0,(-6.8,1.1,-12.7))}
for n,(sc,seat,F) in C.items():
    Z=np.load(f'n04/_w5_{n}.npz'); O=Z['D']>.45; lo=Z['lo'].astype(float); X=[lo[i]+(np.arange(O.shape[i])+.5)*.2 for i in range(3)]; x,y,z=np.meshgrid(*X,indexing='ij'); dx,dy=x-sc[0],y-sc[1]; r=np.hypot(dx,dy); s=np.array(F[:2]); S=np.linalg.norm(s); e=s/S
    q=(O&(r>1.9)&(r<2.6)).sum((0,1)); seat=X[2][np.flatnonzero(q>.5*q.max())[-1]]+.1; print('seat',round(seat,2)); fix=np.zeros(O.shape,bool); fix[[0,-1]]=1; fix[:,[0,-1]]=1; fix[:,:,[0,-1]]=1; far=np.zeros(O.shape,bool); far[9:-9,9:-9,9:-9]=1
    ring=O&(r>1.7)&(r<2.75)&(z<seat)&(z>seat-.45); wall=O&(r>1.65)&(r<2.05)&(z<seat)&(z>seat-1.5)&((dx*e[0]+dy*e[1])>.5*r)
    a=np.degrees(np.arctan2(dy,dx))//30; print(n,O.shape,O.sum(),'ring',ring.sum(),'wall',wall.sum(),'ring cells per 30 deg',[int((ring&(a==k)).sum()) for k in range(-6,6)],'dir',round(float(np.degrees(np.arctan2(e[1],e[0])))),flush=True)
    A=g.solve(O,fix,ring,(0,0,F[2])); B=g.solve(O,fix,wall,(s[0],s[1],0)); W=g.solve(O,fix,ring,(s[0],s[1],0))
    print(' stiffness side: wall',round(S/B[4]),'ring',round(S/W[4]))
    g.rep(' spread B',A[0],A[1]+B[1],B[2],B[3],B[4],lo,far); g.rep(' spread A',A[0],A[1]+W[1],W[2],W[3],W[4],lo,far)
