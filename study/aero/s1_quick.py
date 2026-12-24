"""1단계 빠른 시험: 답이 뻔한 것. 결과 results/s1_quick.json"""
from aerolib import *; import math
R = []; ok = lambda n, v, t, tol: (R.append(dict(시험=n, 값=float(v), 정답=float(t), 허용=tol, 합격=bool(abs(v-t) <= tol))), print(R[-1]))
# 타원 날개 e=1 (양력선)
b, S = 2., .408; c0 = 4*S/math.pi/b; L = LLT(b, lambda y: c0*math.sqrt(max(1-(2*y/b)**2, 1e-9)), lambda y: 0., 120); r = L.solve(5., lambda ae, y: 2*np.pi*np.radians(ae)); AR = b*b/L.S
ok('양력선 타원 e', r['CL']**2/(np.pi*AR*r['CDi']), 1., .01)
ye = np.sin(np.linspace(0, np.pi/2, 25)); el = ['E', '0', '0 0 0', f'{L.S} {.204} 2.0', '0 0 0', '0', 'SURFACE', 'E', '10 1.0 48 1.0', 'YDUPLICATE', '0'];
for y in ye: cc = max(c0*math.sqrt(1-y*y), 2e-3); el += ['SECTION', f'{-.25*cc:.6f} {y:.6f} 0 {cc:.6f} 0']
El = avl('\n'.join(el)+'\n', [dict(a=5)])[0]; ok('타원 날개 CL: 양력선 - AVL', r['CL'], El['CLtot'], .008); ok('타원 날개 e (AVL Trefftz)', El['e'], 1., .01)
# 직사각 AR 9.804 양력 기울기: 양력선 ↔ AVL
L2 = LLT(2., lambda y: .204, lambda y: 0., 80); r2 = L2.solve(2., lambda ae, y: 2*np.pi*np.radians(ae)); w0 = dict(W, inc=0., wash=0.)
A = avl(avl_text(w0, tail=False, foil=False), [dict(a=0), dict(a=2)]); ok('대칭 날개 받음각 0 양력 (AVL)', A[0]['CLtot'], 0, 1e-4); ok('직사각 CL 2도: 양력선 - AVL', r2['CL'], A[1]['CLtot'], .006)
ok('AVL e (직사각)', A[1]['e'], .95, .06)
# 축·부호·기준: 좌우 대칭, 힘 방향
B = avl(avl_text(), [dict(a=2), dict(a=2, b=3), dict(a=2, b=-3), dict(a=2, ele=2), dict(a=2, ail=2), dict(a=2, rud=2), dict(a=2, p=.02)])
ok('옆미끄럼 0 에서 Cn', B[0]['Cntot'], 0, 1e-4); ok('Cn(β)+Cn(-β)', B[1]['Cntot']+B[2]['Cntot'], 0, 1e-4)
print('β +3: CY %.4f Cl %.4f Cn %.4f'%(B[1]['CYtot'], B[1]['Cltot'], B[1]['Cntot'])); print('ele +2 (뒷전 아래): dCm %.4f'%(B[3]['Cmtot']-B[0]['Cmtot'])); print('ail +2: Cl %.4f Cn %.4f'%(B[4]['Cltot'], B[4]['Cntot'])); print('rud +2: Cn %.4f CY %.4f'%(B[5]['Cntot'], B[5]['CYtot']))
ok('기준 넓이 x: 양력 N (20 m/s, CL 1)', .5*RHO*400*.408, 99.96, .1); ok('레이놀즈 수 (69 km/h, 시위 204)', 69/3.6*.204/NU, 2.68e5, 3e3)
# XFOIL NACA0012
X = xfoil(None, 3e6, [0, 4], naca='0012'); ok('XFOIL NACA0012 받음각 0 양력', X[0, 1], 0, 1e-3); ok('XFOIL NACA0012 Re 3e6 a=4 (NASA/Ladson 약 0.44)', X[1, 1], .44, .02)
save('s1_quick.json', dict(stamp(), 시험=R, AVL_부호=dict(β3={k: B[1][k] for k in ('CYtot', 'Cltot', 'Cntot')}, ele2_dCm=B[3]['Cmtot']-B[0]['Cmtot'], ail2_Cl=B[4]['Cltot'], rud2_Cn=B[5]['Cntot'], p02_Cl=B[6]['Cltot']))); print(sum(q['합격'] for q in R), '/', len(R))
print(B[0]['raw'][:3000])
