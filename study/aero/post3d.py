"""겉면 결과에서 부위별 압력/마찰 항력을 다시 적분 (SU2 값과 비교), Cp 분포 점검. python post3d.py <답 폴더>..."""
from s4_rans3d import *; import pyvista as pv
def surf_parts(name, a=3.):
    m = pv.read(W3/name/'surface.vtu'); mesh = name.split('_')[0]; P = np.asarray(m.points)*1e3; F = m.cells_dict[5]; z = np.load(WORK/f'surf_{mesh}.npz'); c0 = z['P'][z['F']].mean(1); D, i = cKDTree(c0).query(P[F].mean(1)); L = z['L'][i]; n0 = np.cross(z['P'][z['F']][:, 1]-z['P'][z['F']][:, 0], z['P'][z['F']][:, 2]-z['P'][z['F']][:, 0])[i]; q = np.radians(a); d = np.array([np.cos(q), 0, np.sin(q)]); l = np.array([-np.sin(q), 0, np.cos(q)])
    cp = np.asarray(m['Pressure_Coefficient'])[F].mean(1); cf = np.asarray(m['Skin_Friction_Coefficient'])[F].mean(1); A = np.linalg.norm(n0, axis=1)/2e6; fp = -cp[:, None]*n0/2e6/.204; ff = cf*A[:, None]/.204
    return dict(L=L, c=c0[i], cp=cp, tab={p: dict(압력=float((fp[L == p]@d).sum()), 마찰=float((ff[L == p]@d).sum()), 양력=float(((fp+ff)[L == p]@l).sum()), 면적=float(A[L == p].sum())) for p in sorted(set(L))}, yp=np.asarray(m['Y_Plus']), 어긋남mm=float(D.max()))
if __name__ == '__main__':
    for n in sys.argv[1:]:
        R = surf_parts(n); print(n, '면 맞춤 mm', round(R['어긋남mm'], 4), 'y+ 중앙/99%', np.percentile(R['yp'], [50, 99]).round(2)); [print(' ', k, {a: round(b, 5) for a, b in v.items()}) for k, v in R['tab'].items()]; w = R['cp'] > 1.05; print('  Cp>1.05 면', int(w.sum()), {k: (int((R['L'][w] == k).sum()), round(float(R['cp'][w & (R['L'] == k)].max()), 2)) for k in set(R['L'][w])})
