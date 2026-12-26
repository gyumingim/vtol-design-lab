"""뿌리 핀 먼 받침 (C2) 둘레 살의 평면 응력 풀이 (사각 요소 0.125 mm). 구멍 반쪽에 cos 꼴 압력, 스파 쪽 옆면 고정. 값 = 가장 큰 주응력 MPa (구멍 곁 1.5칸은 뺌). python pin_ring_fe.py -> out/pin_ring.json"""
import json; from jwing import *; import scipy.sparse as sp, scipy.sparse.linalg as sl, shapely
from shapely.geometry import Polygon, box as sb
def sec(y): a, b = wsec(y); return Polygon(np.vstack([a[:, [0, 2]], b[::-1][:, [0, 2]]]))
def fe(solid,F,L,sgn,h=.2,nu=.36,E=2700.):
    x0,z0,x1,z1=solid.bounds; xs=np.arange(x0,x1,h)+h/2; zs=np.arange(z0,z1,h)+h/2; X,Z=np.meshgrid(xs,zs,indexing='ij'); K=shapely.contains_xy(solid,X,Z)&(np.hypot(X-286,Z-72)>7.0)
    nx,nz=K.shape; nid=lambda i,j:i*(nz+1)+j; I,J=np.nonzero(K); g=1/np.sqrt(3)
    D=E/(1-nu**2)*np.array([[1,nu,0],[nu,1,0],[0,0,(1-nu)/2]]); 
    def B(a,b): dx=np.array([-(1-b),(1-b),(1+b),-(1+b)])/4*2/h; dz=np.array([-(1-a),-(1+a),(1+a),(1-a)])/4*2/h; M=np.zeros((3,8)); M[0,::2]=dx; M[1,1::2]=dz; M[2,::2]=dz; M[2,1::2]=dx; return M
    ke=sum(B(a,b).T@D@B(a,b) for a in(-g,g) for b in(-g,g))*h*h/4
    n=np.c_[nid(I,J),nid(I+1,J),nid(I+1,J+1),nid(I,J+1)]; d=np.stack([2*n,2*n+1],-1).reshape(len(n),8); N=2*(nx+1)*(nz+1)
    A=sp.coo_matrix((np.tile(ke.ravel(),len(n)),(np.repeat(d,8,1).ravel(),np.tile(d,(1,8)).ravel())),(N,N)).tocsr()
    f=np.zeros(N); ed=[]
    for i,j in zip(I,J):      # 구멍 위쪽 반에 cos 압력
        r=np.hypot(xs[i]-286,zs[j]-72)
        if r<7.0+h*1.2: c=(zs[j]-72)/r*sgn; c>0 and ed.append((i,j,c,(xs[i]-286)/r,(zs[j]-72)/r))
    w=sum(c*abs(e) for _,_,c,_,e in ed); 
    for i,j,c,ex,ez in ed:
        for q in (nid(i,j),nid(i+1,j),nid(i+1,j+1),nid(i,j+1)): f[2*q]+=F/L*c*ex/w/4; f[2*q+1]+=F/L*c*ez/w/4
    fix=np.unique(np.concatenate([2*nid(0,np.arange(nz+1)),2*nid(0,np.arange(nz+1))+1])); used=np.unique(d); fr=np.setdiff1d(used,fix); u=np.zeros(N); u[fr]=sl.spsolve(A[fr][:,fr].tocsc(),f[fr])
    s=(D@B(0,0)@u[d].T).T; p=(s[:,0]+s[:,1])/2+np.hypot((s[:,0]-s[:,1])/2,s[:,2]); q=(s[:,0]+s[:,1])/2-np.hypot((s[:,0]-s[:,1])/2,s[:,2]); k=(xs[I]>x0+2)&(np.hypot(xs[I]-286,zs[J]-72)>7.0+1.5*h); m=np.argmax(np.maximum(p,-q)*k); v=np.maximum(p,-q)[k]; return round(float(v.max()),1),round(float(np.percentile(v,99.5)),1)
if __name__ == '__main__':
    now = {}; opt = {}; disc = shapely.Point(286, 72).buffer(9.8); wall = {str(y): round(sec(y).exterior.distance(shapely.Point(286, 72))-7.15, 2) for y in (213, 225.5, 238)}
    for y in (213, 225.5, 238): now[str(y)] = [fe(sec(y).intersection(disc).intersection(sb(277.2, 0, 300, 200)), 100., 10., s, h=.125)[0] for s in (1, -1)]      # 10 N/mm
    for y in (193, 215.5, 238): opt[str(y)] = [fe(sec(y).intersection(sb(276, 0, 296, 200)), 100., 10., s, h=.125)[0] for s in (1, -1)]
    r = dict(unit='MPa per 10 N/mm', wall_mm=wall, now=now, box20=opt); print(json.dumps(r)); (HERE/'out/pin_ring.json').write_text(json.dumps(r, indent=1), encoding='utf8')
