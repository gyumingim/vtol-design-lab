"""평면 응력 (등방 55 GPa 가정). A: 날개 리브 = 겉 둘레에 비틀림 전단 흐름 q=T/2A (PLA 바닥 1 mm + 카본 2 mm), 스파 구멍 고정, 핀 = cos 압력. B: 옆판에 C45 핀 Ø12.2 (241, 76.29), Ø8.2 (310, 73.73) 추가. python ../cad/runjob.py 14 plate_edge.py rib .2 | c45 .2 0 1 (0 = 지금 덧판, 1 = 바깥 덧판을 판 윗변까지). 구멍 가장자리 한 칸 반 안은 계단 그물이라 어림"""
import sys,os,pathlib; R=pathlib.Path(__file__).resolve().parents[1].as_posix()+'/'; sys.path[:0]=[R+'cad/joints',R]; os.chdir(R+'cad/joints')
from jwing import *; import shapely, make_wing as W_, scipy.sparse as sp, scipy.sparse.linalg as sl
from shapely.geometry import Point,box as sb,Polygon
import shapely.affinity
def fe(S,ET,loads,h,fix,line=None,nu=.3,report=(),lims=None):
    """ET(X,Z)=Σ E t (N/mm). loads=[(x,z,r,F,deg)]: deg 0=위. report=[(이름,x,z,r0,r1)] 응력 = 카본 (E 55000) 의 것"""
    x0,z0,x1,z1=S.bounds; xs=np.arange(x0-h,x1+h,h)+h/2; zs=np.arange(z0-h,z1+h,h)+h/2; X,Z=np.meshgrid(xs,zs,indexing='ij'); K=shapely.contains_xy(S,X,Z); et=ET(X,Z); K&=et>0
    nx,nz=K.shape; I,J=np.nonzero(K); nid=lambda i,j:i*(nz+1)+j; g=3**-.5; D=1/(1-nu**2)*np.array([[1,nu,0],[nu,1,0],[0,0,(1-nu)/2]])
    def B(a,b): dx=np.array([-(1-b),(1-b),(1+b),-(1+b)])/2/h; dz=np.array([-(1-a),-(1+a),(1+a),(1-a)])/2/h; M=np.zeros((3,8)); M[0,::2]=dx; M[1,1::2]=dz; M[2,::2]=dz; M[2,1::2]=dx; return M
    ke=sum(B(a,b).T@D@B(a,b) for a in(-g,g) for b in(-g,g))*h*h/4; n=np.c_[nid(I,J),nid(I+1,J),nid(I+1,J+1),nid(I,J+1)]; d=np.stack([2*n,2*n+1],-1).reshape(len(n),8); N=2*(nx+1)*(nz+1)
    A=sp.coo_matrix(((et[I,J][:,None]*ke.ravel()).ravel(),(np.repeat(d,8,1).ravel(),np.tile(d,(1,8)).ravel())),(N,N)).tocsr(); f=np.zeros(N); cx,cz=xs[I],zs[J]
    for x,z,r_,F,deg in loads:
        ux,uz=np.sin(np.radians(deg)),np.cos(np.radians(deg)); r=np.hypot(cx-x,cz-z); c=((cx-x)*ux+(cz-z)*uz)/np.maximum(r,1e-9); k=(r<r_+1.2*h)&(c>0); w=c[k]*et[I,J][k]; q=w/(w*c[k]).sum()*F
        for m in range(4): np.add.at(f,2*n[k,m],q*(cx[k]-x)/r[k]/4); np.add.at(f,2*n[k,m]+1,q*(cz[k]-z)/r[k]/4)
    if line is not None:
        P,q=line; L_=P.length; s=np.arange(.25,L_,.5); p=shapely.get_coordinates(shapely.line_interpolate_point(P,s)); t=shapely.get_coordinates(shapely.line_interpolate_point(P,np.minimum(s+.2,L_)))-shapely.get_coordinates(shapely.line_interpolate_point(P,s-.2)); t/=np.linalg.norm(t,axis=1)[:,None]; from scipy.spatial import cKDTree
        i=cKDTree(np.c_[cx,cz]).query(p)[1]
        for m in range(4): np.add.at(f,2*n[i,m],q*.5*t[:,0]/4); np.add.at(f,2*n[i,m]+1,q*.5*t[:,1]/4)
        print('   둘레 하중 합',np.round(f.reshape(-1,2).sum(0),1))
    fr=np.setdiff1d(np.unique(d),np.unique(d[fix(cx,cz)])); u=np.zeros(N); A_=A[fr][:,fr].tocsc(); u[fr]=sl.splu(A_,permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.,options=dict(SymmetricMode=True)).solve(f[fr]); s=55000*(D@B(0,0)@u[d].T).T; a=(s[:,0]+s[:,1])/2; b=np.hypot((s[:,0]-s[:,1])/2,s[:,2]); o={}
    for nm,x,z,r0,r1 in report:
        r=np.hypot(cx-x,cz-z); k=(r>r0+1.5*h)&(r<r1)&((lims is None) or lims(cx,cz)); p=np.where(k,np.maximum(a+b,-(a-b)),0); m=p.argmax(); t=np.where(k,a+b,0); sh=np.where(k,b,0); o[nm]=(round(float(p.max())),[round(float(cx[m]),1),round(float(cz[m]),1)],'당김',round(float(t.max())),'전단',round(float(sh.max())),'SF',round(200/float(p.max()),2))
    return o
h=float(sys.argv[2])
if sys.argv[1]=='rib':
    a,b=wsec(115.); SE=Polygon(np.vstack([a[:,[0,2]],b[::-1][:,[0,2]]])).buffer(0); net=W_.rib_net(); T=32.9e3; F=T/79; q=T/2/SE.area; print('단면 넓이',round(SE.area),'q',round(q,2)); inner=net.exterior; INR=Polygon(inner)
    holes=[Point(x,z).buffer(d/2,48) for x,z,d in W_.RB['holes'] if x!=286]+[Polygon(r) for r in net.interiors if len(r.coords)<9]
    for z in (72.,73.):
        for top,dt in (((0.,2.),) if z<73 else ((0.,1.),(0.,2.),(.8,1.))):
            I2=INR if not top else Polygon(np.array(INR.exterior.coords)).union(INR.intersection(sb(272,75,300,100)).buffer(top).intersection(SE.buffer(-1.3)))
            S=SE; 
            for q_ in holes: S=S.difference(q_)
            S=S.difference(Point(286,z).buffer(7.05,64)).intersection(sb(100,0,360,200)); C2=I2.difference(Point(286,z).buffer(8.0,64)); ear=I2
            DB=I2.intersection(sb(268,50,304,100)); print('   덧판',dt,'mm 넓이',round(DB.area-156),'g/장',round((DB.area-156)*dt*1.55e-3,2)); et=lambda X,Z: 2700.*1.*1+55000*(2.*shapely.contains_xy(I2,X,Z)+dt*shapely.contains_xy(DB,X,Z))
            lim=lambda X,Z: shapely.contains_xy(I2.buffer(-h),X,Z)
            for sg in (1,-1):
                E_=SE.exterior if SE.exterior.is_ccw else shapely.LineString(np.array(SE.exterior.coords)[::-1])
                # 핀이 위로 (sg 1): 스파 둘레 모멘트 = x·Fz -> 시계 반대 (x→z) +; 둘레는 그 반대로
                L=shapely.LineString(np.array(E_.coords)[::-1] if sg>0 else np.array(E_.coords))
                o=fe(S,et,[(286,z,7.05,F,0 if sg>0 else 180)],h,lambda x,zz:np.hypot(x-207,zz-73.5)<10.2+1.2*h,line=(L,q),report=[('핀 구멍 둘레',286,z,7.05,14),('구멍 가장자리 칸까지',286,z,7.05-1.5*h,14),('덧판 밖',268,73,-9,30)],lims=lim); print('리브 h',h,'z',z,'위쪽 카본 더',top,'덧판',dt,'핀이','위로' if sg>0 else '아래로',o,flush=True)
else:
    keel=IF['keel']; OUT=Polygon(keel['outline']); PF=(241.,76.29,6.1); PR=(310.,73.73,4.1); PZ=73.; H=[(q['x'],q['z'],q['d']/2) for q in keel['holes'] if q['k']!='뿌리 핀' and q['x']>200]+[(286.,PZ,7.2),PF,PR]
    def run(tag,out=None,odz=None,F=540.,dirs=(0,),t2=0.):
        O=out or OUT; tl=O.intersection(sb(274,60.5,334,90)); t_=keel['pin_doubler']['tail']['z']; p1=O.intersection(sb(276,60.5,300,84)); p2=sb(300,t_[0],342,odz or t_[1])
        if odz: p2=p2.intersection(O.union(sb(334,t_[0],342,t_[1])))
        fd=O.intersection(sb(200,58,232,95)); S=O.union(p1).union(p2).intersection(sb(196,0,342,200))
        for x,z,r in H: S=S.difference(Point(x,z).buffer(r,48))
        et=lambda X,Z: 55000*(2.*shapely.contains_xy(O,X,Z)+(2.+t2)*shapely.contains_xy(tl,X,Z)+2.*shapely.contains_xy(p1.union(p2),X,Z)+4.5*shapely.contains_xy(fd,X,Z))
        for dg in dirs:
            for sg in (1,-1):
                f=F*sg; L=[(*PR,abs(f),dg if sg>0 else dg+180)]
                if dg==0: L+=[(*PF,abs(f),180 if sg>0 else 0),(286.,PZ,7.2,F*69/79,180 if sg>0 else 0)]
                o=fe(S,et,L,h,lambda x,z:np.hypot(x-207,z-73.5)<10.2+1.2*h,report=[('뒤 핀 310',*PR,11),('앞 핀 241',*PF,14),('뿌리 핀',286.,PZ,7.2,12),('M3 300',300,73,1.7,4.5),('M3 320',320,71.6,1.7,4.5),('M3 253,86',253,86,1.7,4.),('M3 253,66',253,66,1.7,4.),('M3 229',229,86,1.7,4.)]); print(tag,'h',h,'방향',dg if sg>0 else dg+180,{k:v for k,v in o.items() if dg==0 or '310' in k},flush=True)
    V=sys.argv[3:]
    if '0' in V: run('지금 모양',dirs=(0,45,90))
    if '1' in V: run('바깥 덧판만 판 윗변까지',odz=90.)
    for e in (1.,2.,3.):
        if f'e{e:g}' in V:
            up=OUT.union(shapely.affinity.translate(OUT.intersection(sb(296,60,334,90)),0,e).intersection(sb(299,70,322,95))).buffer(.01); run(f'판·안 덧판·바깥 덧판 윗변 +{e:g}',out=up,odz=90.)
            if e==2.: run(f'판·안 덧판 +{e:g}, 바깥 덧판은 76.3 그대로',out=up)
