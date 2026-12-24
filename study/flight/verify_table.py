"""공력표 읽기 확인: 바람 방향 9개에서 plant.aero 가 표의 그 칸 값과 같은지, RANS 와 나란히. python verify_table.py -> results/verify_table.txt"""
import pin
from plant import *
a=load_aero(); P=build(aero=a); d=json.loads(AERO.read_bytes()); print(a['sha'],'al끝',a['al'][:4],a['al'][-4:]); al,be=a['al'],a['be']
r=P.scale[6:9]; q=.5*1.225*36*P.Sref; bad=0
for psi in (0,45,60,90,120,150,180,-120,-150):
    p=np.radians(psi); v=np.array([6*np.cos(p),6*np.sin(p),0.]); F,M=aero(P,v,np.zeros(3),np.zeros(3),0.); M=M-cross(r,F); c=np.r_[F/q,M/q/np.array([2.,P.cref,2.])]; A=0. if abs(psi)<=90 else 180.; B=psi if abs(psi)<=90 else np.sign(psi)*180-psi
    e=np.array([[np.interp(B,be,a['st'][k][i]) for k in range(6)] for i in [int(np.argmin(abs(al-A)))]][0]); m=[v for k,v in d['crosswind_90deg']['RANS'].items() if k==f'psi{psi}_A25_SA_v32']; print(psi,c.round(4),'표',e.round(4),'RANS',[m[0].get(k) for k in ('CX','CY','CZ','Cl','Cm','Cn')] if m else '-'); bad=max(bad,abs(c-e).max())
print('최대 차이',bad,'±180 이음', abs(a['st'][:,0]-a['st'][:,-1]).max(), '감쇠180',a['damp'][:,-1].round(2),'조종180 ele25',a['ele'][:,-1,-1].round(3),'rud25',a['rud'][:,-1,-1].round(3))
for g in (0.,1.): F,M=aero(P,np.array([-6.,0,.01]),np.zeros(3),np.zeros(3),g); F2,M2=aero(P,np.array([-6.,0,-.01]),np.zeros(3),np.zeros(3),g); print('뒤바람 멈춘프롭',g,(F/q).round(4),'±w 이음 차',abs(F-F2).max().round(4),abs(M-M2).max().round(4))
