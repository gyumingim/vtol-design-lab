"""붐 고리와 C45 볼의 살 두께 지도 (줄 = 축 방향 자리, 칸 = 각도). python wall_map.py"""
from wall_check import *
for nm, p, a, b, D, w in (('C3O 앞 고리', 'C3O_R', (120.5, BY, BZ), (149.5, BY, BZ), 28.3, 1), ('C3I 앞 고리', 'C3I_R', (120.5, BY, BZ), (149.5, BY, BZ), 28.3, -1), ('C45', 'C45', tx(284.5), tx(329.5), 28.3, 1)):
    m = load(p); a, b = np.array(a, float), np.array(b, float); print(nm); D_ = np.arange(-90, 91, 15.); print('각도(+위)', D_.astype(int))
    for f in np.linspace(0, 1, 8):
        o = a+(b-a)*f; r = []
        for g in np.radians(D_):
            d = np.array([0, w*np.cos(g), np.sin(g)]); tri = m.triangles; A, E1, E2 = tri[:, 0], tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0]; h = np.cross(d, E2); det = (E1*h).sum(1); k = abs(det) > 1e-10; q = np.where(k, 1/np.where(k, det, 1), 0); s = o-A; U = q*(s*h).sum(1); c = np.cross(s, E1); V = q*(c@d); t = q*(E2*c).sum(1); t = np.unique(t[k & (U >= -1e-7) & (V >= -1e-7) & (U+V <= 1+1e-7) & (t > .05)].round(2)); r.append('/'.join(f'{x:.1f}' for x in t[:4]-14.15) or '-')
        print(round(o[0], 1), ' '.join(f'{x:>19}' for x in r))
