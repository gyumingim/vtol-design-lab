"""평면 응력 (등방 55 GPa 가정). A: 날개 리브 = 겉 둘레에 비틀림 전단 흐름 q=T/2A (PLA 바닥 1 mm + 카본 2 mm), 스파 구멍 고정, 핀 = cos 압력. B: 옆판에 C45 핀 Ø12.2 (241, 76.29), Ø8.2 (310, 73.73) 추가. python ../cad/runjob.py 14 plate_edge.py rib .2 | c45 .2 0 1 (0 = 지금 덧판, 1 = 바깥 덧판을 판 윗변까지). 구멍 가장자리 한 칸 반 안은 계단 그물이라 어림"""
import sys,os,pathlib,json; R=pathlib.Path(__file__).resolve().parents[1].as_posix()+'/'; sys.path[:0]=[R+'cad/joints',R]; os.chdir(R+'cad/joints')
from jwing import *; import shapely, make_wing as W_, scipy.sparse as sp, scipy.sparse.linalg as sl
from shapely.geometry import Point,box as sb,Polygon
import shapely.affinity
def fe(S,ET,loads,h,fix,line=None,nu=.3,report=(),lims=None,body=None):
    """ET(X,Z)=Σ E t (N/mm). loads=[(x,z,r,F,deg)]: deg 0=위. report=[(이름,x,z,r0,r1)] 응력 = 카본 (E 55000) 의 것"""
    x0,z0,x1,z1=S.bounds; xs=np.arange(x0-h,x1+h,h)+h/2; zs=np.arange(z0-h,z1+h,h)+h/2; X,Z=np.meshgrid(xs,zs,indexing='ij'); K=shapely.contains_xy(S,X,Z); et=ET(X,Z); K&=et>0
    nx,nz=K.shape; I,J=np.nonzero(K); nid=lambda i,j:i*(nz+1)+j; g=3**-.5; D=1/(1-nu**2)*np.array([[1,nu,0],[nu,1,0],[0,0,(1-nu)/2]])
    def B(a,b): dx=np.array([-(1-b),(1-b),(1+b),-(1+b)])/2/h; dz=np.array([-(1-a),-(1+a),(1+a),(1-a)])/2/h; M=np.zeros((3,8)); M[0,::2]=dx; M[1,1::2]=dz; M[2,::2]=dz; M[2,1::2]=dx; return M
    ke=sum(B(a,b).T@D@B(a,b) for a in(-g,g) for b in(-g,g))*h*h/4; n=np.c_[nid(I,J),nid(I+1,J),nid(I+1,J+1),nid(I,J+1)]; d=np.stack([2*n,2*n+1],-1).reshape(len(n),8); N=2*(nx+1)*(nz+1)
    A=sp.coo_matrix(((et[I,J][:,None]*ke.ravel()).ravel(),(np.repeat(d,8,1).ravel(),np.tile(d,(1,8)).ravel())),(N,N)).tocsr(); f=np.zeros(N); cx,cz=xs[I],zs[J]
    for x,z,r_,F,deg in loads:
        ux,uz=np.sin(np.radians(deg)),np.cos(np.radians(deg)); r=np.hypot(cx-x,cz-z); c=((cx-x)*ux+(cz-z)*uz)/np.maximum(r,1e-9); k=(r<r_+1.2*h)&(c>0); w=c[k]*et[I,J][k]; q=w/(w*c[k]).sum()*F
        for m in range(4): np.add.at(f,2*n[k,m],q*(cx[k]-x)/r[k]/4); np.add.at(f,2*n[k,m]+1,q*(cz[k]-z)/r[k]/4)
    if body is not None:      # 풀이 붙은 넓이에 고르게 나눈 힘 (x 에 비례하는 세로 힘 = 비틀림)
        q=body(cx,cz)
        for m in range(4): np.add.at(f,2*n[:,m]+1,q/4)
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
    keel=IF['keel']; ol=keel['outline'] if 'R100' in sys.argv or 'smooth' not in sys.argv else json.loads(__import__('subprocess').check_output(['git','show','bbc8614:./cad/iface.json'],cwd=R+'.').decode('utf8'))['keel']['outline']      # iface 의 아랫변은 이미 R100. 다른 R 은 고치기 전 바깥선에서
    if 'smooth' in sys.argv: ol=[{(273.5,60.5):[281.,60.5],(298.5,60.5):[291.,60.5]}.get(tuple(q),q) for q in ol]      # 아랫변 턱의 45도 비탈을 길게, 오목한 모서리는 R15
    OUT=Polygon(ol).intersection(sb(196,0,342,200)); RR=next((float(a[1:]) for a in sys.argv if a[0]=='R'),15.); OUT=OUT.union(OUT.buffer(RR,quad_segs=96).buffer(-RR,quad_segs=96).intersection(sb(250,50,330,72))) if 'smooth' in sys.argv else OUT; DI=Polygon(keel['tail_doubler']['outline']) if 'outline' in keel['tail_doubler'] else OUT; PF=(236.,76.48,4.1) if 'pf236' in sys.argv else (241.,76.29,6.1); PR=(310.,73.73,4.1); PZ=73.; H=[(q['x'],q['z'],q['d']/2) for q in keel['holes'] if q['k']!='뿌리 핀' and q['x']>200]+[(286.,PZ,7.2),PF,PR]
    def run(tag,out=None,odz=None,F=540.,dirs=(0,),t2=0.,fw=276,fz=(60.5,84.),ft=2.,PL=None,glue=0.,scr=0,inn=0.):      # fw = 바깥 덧판 앞 끝 x, PL = 핀 힘 {'R': (Fx, Fz), 'F': (Fx, Fz)} N
        O=out or OUT; tl=O.intersection(sb(274,60.5,334,90)); t_=keel['pin_doubler']['tail']['z']; p1=O.intersection(sb(276,60.5,300,84)).union(O.intersection(sb(fw,fz[0],277,fz[1])) if fw<276 else Polygon()); p2=sb(300,t_[0],342,odz or t_[1])
        if odz: p2=p2.intersection(O.union(sb(334,t_[0],342,t_[1])))
        fd=O.intersection(sb(200,58,232,95)); S=O.union(p1).union(p2).intersection(sb(196,0,342,200)); fwd=O.intersection(sb(fw,fz[0],276,fz[1])) if fw<276 else Polygon(); print('   앞으로 늘린 덧판 2장 g',round(2*fwd.area*ft*1.55e-3,1))
        for x,z,r in H: S=S.difference(Point(x,z).buffer(r,48))
        et=lambda X,Z: 55000*(2.*shapely.contains_xy(O,X,Z)+(inn*shapely.contains_xy(DI.intersection(sb(232,58,334,95)),X,Z) if inn else (2.+t2)*shapely.contains_xy(tl,X,Z))+2.*shapely.contains_xy(p1.union(p2),X,Z)+(ft-2.)*shapely.contains_xy(fwd,X,Z)+2.5*shapely.contains_xy(fd,X,Z)+2.*shapely.contains_xy(fd.intersection(DI),X,Z))
        for dg in dirs:
            for sg in (1,-1):
                f=F*sg; L=[(*PR,abs(f),dg if sg>0 else dg+180)]
                if dg==0: L+=[(*PF,abs(f),180 if sg>0 else 0),(286.,PZ,7.2,F*69/79,180 if sg>0 else 0)]
                if PL: (a,b),(c,d)=PL['R'],PL['F']; Mo=(b*(310-207)-a*(73.73-73.5)+d*(PF[0]-207)-c*(PF[1]-73.5))/79; an=lambda x,z:float(np.degrees(np.arctan2(sg*x,sg*z))); L=[(*PR,np.hypot(a,b),an(a,b)),(*PF,np.hypot(c,d),an(c,d)),(286.,PZ,7.2,abs(Mo),180 if sg*Mo>0 else 0)]      # 뿌리 핀이 앞 스파 둘레 모멘트를 모두 받음
                bd=None
                if glue:      # 풀이 붙은 채 비틀림 glue N·m: C45 옆면 x 222~334, z 62~88 에 고르게, 뿌리 핀과 앞 스파가 받음
                    def bd(X,Z):
                        k=(X>222)&(X<334)&(Z>62)&(Z<88); w=k*(X-X[k].mean()); return sg*glue*1e3*w/(w*(X-207)).sum()
                    L=[(286.,PZ,7.2,glue*1e3/79,180 if sg>0 else 0)]
                if scr:      # 풀 대신 나사 6개가 x 에 비례해 나눠 받음
                    bd=None; Q6=[(229.,66.),(229.,86.),(256.,75.5),(272.,69.),(300.,73.),(320.,71.6)]; xm=np.mean([q[0] for q in Q6]); w6=[q[0]-xm for q in Q6]; c6=sg*glue*1e3/sum(w*(q[0]-207) for w,q in zip(w6,Q6)); L=[(286.,PZ,7.2,glue*1e3/79,180 if sg>0 else 0)]+[(*q,1.7,abs(c6*w),0 if c6*w>0 else 180) for w,q in zip(w6,Q6)]
                o=fe(S,et,L,h,lambda x,z:np.hypot(x-207,z-73.5)<10.2+1.2*h,body=bd,lims=lambda X,Z:np.all([np.hypot(X-x,Z-z)>r+1.5*h for x,z,r in H],0),report=[('뒤 핀 310',*PR,11),('앞 핀',*PF,14),('뿌리 핀',286.,PZ,7.2,12),('M3 300',300,73,1.7,4.5),('M3 320',320,71.6,1.7,4.5),('M3 256',256,75.5,1.7,4.5),('M3 272',272,69,1.7,4.5),('판 어디서나 (x 230~312, 가장자리까지)',271,75,-9,41),('M3 229',229,86,1.7,4.)]); print(tag,'h',h,'방향',dg if sg>0 else dg+180,{k:v for k,v in o.items() if dg==0 or '310' in k},flush=True)
    V=sys.argv[3:]; J=dict(PL=dict(R=(38,703),F=(-32,-686)) if 'pf236' in V else dict(R=(41,753),F=(-34,-735)))      # joints 12-29: 풀 없이 53 N·m, 오른쪽 판 (임시)
    if 'land' in V:      # 착지 나쁜 쪽 56 N·m, 기준 2.0. ft<두께>
        ft=next((float(a[2:]) for a in V if a[:2]=='ft'),2.); B_=dict(odz=90.,fw=234,fz=(60.5,90.),ft=ft) if 'out' in V else dict(odz=90.,inn=ft)      # 안쪽 덧판을 x 334 까지 한 장으로 (12-30), out = 물린 바깥 모양
        print('안쪽 덧판이 더하는 무게 2장 g',round(2*1.55e-3*(ft*OUT.intersection(sb(232,58,334,95)).area-2*OUT.intersection(sb(274,60.5,334,84)).area),1)); q=56/53; print('R',RR,'덧판',ft,'아랫변이 전보다 내려간 가장 큰 깊이',round(max(Polygon(keel['outline']).intersection(sb(x,40,x+.01,70)).bounds[1]-OUT.intersection(sb(x,40,x+.01,70)).bounds[1] for x in np.arange(250,300,.5)),2))
        P9=lambda F:dict(R=(0,F),F=(0,-F))
        run('착지 56 핀 760 N, 풀 없음 (기준 2.0)',PL=P9(760),**B_); run('시험 69 핀 930 N, 풀 없음 (기준 1.2)',PL=P9(930),**B_); run('착지 56, 옆면 풀로 (기준 2.0)',glue=56.,**B_); run('착지 56, 나사 6개로만 (기준 2.0)',glue=56.,scr=1,**B_); run('시험 69, 옆면 풀로 (기준 1.2)',glue=69.,**B_)
    if 'j0' in V: run('joints 755 N, 지금 모양',**J)
    if 'j1' in V: run('joints 755 N, 바깥 덧판 판 윗변까지',odz=90.,**J)
    if 'j2' in V: run('joints 755 N, 바깥 덧판 판 윗변까지 + 앞으로 x 234',odz=90.,fw=234,fz=(60.5,90.),**J)
    if 'j3' in V: run('joints 755 N, 위 + 앞으로 x 234 를 1 mm 로',odz=90.,fw=234,fz=(60.5,90.),ft=1.,**J)
    if 'j5' in V: run('joints, 위 + 앞으로 x 234 를 2.5 mm 로',odz=90.,fw=234,fz=(60.5,90.),ft=2.5,**J)
    for t in (0.,2.,2.5):
        if f'g{t:g}' in V: run(f'풀이 붙은 채 69 N·m, 앞으로 늘린 덧판 {t:g} mm',odz=90.,glue=69.,**(dict(fw=234,fz=(60.5,90.),ft=t) if t else {}))
    if '0' in V: run('지금 모양',dirs=(0,45,90))
    if '1' in V: run('바깥 덧판만 판 윗변까지',odz=90.)
    for e in (1.,2.,3.):
        if f'e{e:g}' in V:
            up=OUT.union(shapely.affinity.translate(OUT.intersection(sb(296,60,334,90)),0,e).intersection(sb(299,70,322,95))).buffer(.01); run(f'판·안 덧판·바깥 덧판 윗변 +{e:g}',out=up,odz=90.)
            if e==2.: run(f'판·안 덧판 +{e:g}, 바깥 덧판은 76.3 그대로',out=up)
