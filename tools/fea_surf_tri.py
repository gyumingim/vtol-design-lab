# 세모 단면 보 (독립 검사 k2 와 같은 도형): 두꺼운 살의 깊은 점이 부품 밖을 읽지 않나. 정답 10 MPa
import sys; sys.path.insert(0,'tools'); import numpy as np, manifold3d as m3, contextlib, io, fea_grid as Q, fea_surf as SF
def R_(ax,d): a=np.radians(d);c,s=np.cos(a),np.sin(a); i,j=[(1,2),(2,0),(0,1)][ax]; M=np.eye(3); M[i,i]=M[j,j]=c; M[i,j]=-s; M[j,i]=s; return M
H,L=4.,24.
for hw in (1.,2.):
    m=m3.Manifold.extrude(m3.CrossSection([[[-hw,0],[hw,0],[0,H]]]),L); I_=2*hw*H**3/36; Mo=10*I_/(2*H/3)
    for h,n in ((1.5,12),(.75,6)):
        for a,t in ((0,0),(17,25),(40,25)):
            R=R_(0,t)@R_(2,a); e=R[:,2]; q=m.to_mesh(); V=np.asarray(q.vert_properties)[:,:3]@R.T+[.3,.4,.1]; c0=R@[0,0,0]+[.3,.4,.1]
            with contextlib.redirect_stdout(io.StringIO()):
                g=Q.Grid(V.astype(float),np.asarray(q.tri_verts),h=h,walls=99,solid=lambda x:np.ones(len(x),bool),n=n,name='t'); g.spring(g.P[::9],1e-4*np.ones(len(g.P[::9]))); f=0; w=(g.P-c0)@R; yc=w[:,1]-H/3
                for s,z in ((1,L),(-1,0)): k=(g.N@e*s>.99); sg=yc[k]*Mo/I_; f=f+g.fpoint(g.P[k],(s*sg*g.W[k])[:,None]*e)
                g.solve_setup(); u=g.solve(f[None])[0]
            x=SF.hot(g,u,e,lambda p:np.abs((p-c0)@e-L/2)>6); print(hw,h,a,t,{k:(round(v['MPa']/10,2),v['깊이']) for k,v in x.items()},flush=True)
