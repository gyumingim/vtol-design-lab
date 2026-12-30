"""가운데 묶음의 끼움 검사 -> out/fit_set.json. GB=2.4 python ../runjob.py 14 fit_set.py
C45 두 쪽, 관과 덧관, 핀, 멈춤 띠·원판, 옆판·덧판, 알루미늄 L 발, B1, B2, B5, B7, E8, E9, 리브 (몸통 y 105, 날개 y 115 와 덧판), 나사·너트, 전선. 모든 짝의 겹침과 0.5 mm 아래 틈.
덧판은 갈기 전 두께, 나사는 산 치수 (M3 축 3.0, 머리 5.5 × 3, 너트 5.5 × 2.4), 관과 핀은 정한 치수. 산 부품을 재기 전이라 모두 그린 값"""
from check import *; import pickle, legparts as LG, nose; J_ = HERE.parent/'joints'; JP = json.load(open(J_/'params.json', encoding='utf8')); C4 = JP['c45']; PJ = P['pin']
def mk(v, f): m = Manifold(Mesh(np.asarray(v, np.float32), np.asarray(f, np.uint32))); assert m.status() == m3.Error.NoError; return m
def pk(n): return mk(*pickle.load(open(J_/f'out/{n}.pkl', 'rb'))['air'][:2])
ax = lambda x: (float(x), 0., float(G.tube_z(x))); tube = lambda x0, x1, D, d: cyl(ax(x0), ax(x1), D)-cyl(ax(x0-1), ax(x1+1), d); yc = lambda x, z, a, b, d: cyl((x, a, z), (x, b, z), d)
def hexa(x, z, y0, y1, w=5.5, flat_front=True): return Manifold.batch_hull([box((x-w/2, y0, z-w/2/np.sqrt(3)), (x+w/2, y1, z+w/2/np.sqrt(3))), box((x-.01, y0, z-w/np.sqrt(3)), (x+.01, y1, z+w/np.sqrt(3)))])      # 납작한 면이 앞을 봄
def parts():
    o = dict(C45_오른=pk('C45_R'), C45_왼=pk('C45_L')); K = IF['keel']; pz = next(h['z'] for h in K['holes'] if h['k'] == '뿌리 핀'); px = PJ['x']
    bores = both(union([yc(px, pz, -1, 40, 14.8)]+[yc(x, ax(x)[2], -1, 40, 8.) for x in C4['pins']['x']]))
    o['꼬리관 뭉치 (덧관까지)'] = union([tube(222, 400, 28.001, 26), tube(222, 400, 26.001, 24), tube(222, 324, 24.001, 21.99), tube(223.5, 248.5, 22, 18), tube(297.5, 322.5, 22, 18), tube(222, 335, 30, 27.99)])-bores
    o['C45 핀 앞'], o['C45 핀 뒤'] = [yc(x, ax(x)[2], -C4['pins']['tip'], C4['pins']['tip'], 8.) for x in C4['pins']['x']]; o['뿌리 핀'] = yc(px, pz, -135, 135, 14.); o['안쪽 스파'] = cyl((207, -200, 73.5), (207, 200, 73.5), 20.)
    for n, m in keel.solids().items(): o[n+' 오른'] = m; o[n+' 왼'] = mir(m)
    for x in LG.FEET: m = LG.alfoot(x); o[f'L 발 {x:g} 오른'] = m; o[f'L 발 {x:g} 왼'] = mir(m)
    o['B5'], o['B7F'], o['B7R'] = load('B5'), load('B7F'), load('B7R'); o.update({n: load(n) for n in ('E8', 'E9')})
    o['B1'], o['B2'] = load('B1'), load('B2'); R = pickle.load(open(J_/'out/rib.pkl', 'rb')); rb = lambda n, y: both(mk(*R[n]['mesh']).translate((0, y, 0)))
    o['몸통 리브 (y 105)'] = rb('BODY_RIB_carbon2', 104.); o['날개 리브 (y 115)'] = rb('WING_RIB_carbon2', 114.); o['날개 리브 덧판'] = rb('WING_RIB_DOUBLER_carbon2', 111.8)
    # 나사: (x, z, 머리 앉는 면 y, 길이). 머리가 바깥
    S = {'M3×16 x 229 z 66': (229, 66, 36.4, 16), 'M3×16 x 229 z 86': (229, 86, 36.4, 16), 'M3×12 x 256': (256, 75.5, 32.5, 12), 'M3×12 x 272': (272, 69, 32.5, 12), 'M3×16 x 300': (300, 73, 35.3, 16), 'M3×16 x 320': (320, 71.6, 35.3, 16), 'M3×8 x 34': (34, 54, 35.6, 8), 'M3×6 x 70': (70, 54, 32.5, 6), 'M3×8 x 106': (106, 56.3, 35.6, 8)}
    nut = {'M3×8 x 34': 30.5, 'M3×6 x 70': 30.5, 'M3×8 x 106': 30.5}
    for n, (x, z, ys, l) in S.items(): m = yc(x, z, ys-l, ys, 3.)+yc(x, z, ys, ys+3, 5.5); m = m+hexa(x, z, nut[n]-2.4, nut[n]) if n in nut else m; o['나사 '+n] = both(m)
    for x, l in ((246., 10.), (328., 16.)): h = LG.FEET[x]['hole']; y1 = LG.FEET[x]['yo']+LG.FO['gap']+LG.FO['t']; o[f'접시머리 M3×{l:g} x {x:g}'] = both(yc(*h, 28.25, 28.2+l, 3.)+cyl((h[0], 28.25, h[1]), (h[0], 29.9, h[1]), 6., 3.)+hexa(*h, y1, y1+2.4))      # 안쪽 덧판에 묻음
    import check as CK; o.update({'나일론 '+k: m for k, m in CK.nylon().items()})
    o.update({'전선 '+k: m for k, m in wires().items()}); return o
def YS_(v): return v
def near(a, b, g):      # 가장 좁은 자리: x 를 10 mm 씩 잘라 봄
    (l, h), (p, q) = bb(a), bb(b); lo, hi = np.maximum(l, p)-.6, np.minimum(h, q)+.6; c = [lo, hi]
    for ax_ in (0, 1, 2):
        w = c[1][ax_]-c[0][ax_]; k = max(1, int(np.ceil(w/8.))); best = (9., None)
        for i in range(k):
            u, v = c[0].copy(), c[1].copy(); u[ax_] = c[0][ax_]+w*i/k-.05; v[ax_] = c[0][ax_]+w*(i+1)/k+.05; A = a^box(u-[.6]*3, v+[.6]*3); B = b^box(u, v)
            if A.is_empty() or B.is_empty(): continue
            d = A.min_gap(B, 1.); best = min(best, (d, (u, v)), key=lambda t: t[0])
        if best[1] is None: return None
        c = list(best[1])
    return np.round((c[0]+c[1])/2, 1).tolist()
if __name__ == '__main__':
    o = parts(); N = list(o); BX = {n: bb(m) for n, m in o.items()}; R_ = []
    for i, a in enumerate(N):
        for b in N[i+1:]:
            if a[:2] == b[:2] == '전선' or (BX[a][0] > BX[b][1]+.5).any() or (BX[b][0] > BX[a][1]+.5).any(): continue
            (l, h), (p, q) = BX[a], BX[b]; u, v = np.maximum(l, p)-1.2, np.minimum(h, q)+1.2; A, B = o[a]^box(u, v), o[b]^box(u, v)
            if A.is_empty() or B.is_empty(): continue
            c = A^B; vol = c.volume(); g = 0. if vol > 1e-4 else A.min_gap(B, .6)
            if vol > 1e-4: j = max(c.decompose(), key=lambda d: d.volume()); w = np.round((bb(j)[0]+bb(j)[1])/2, 1).tolist(); dp = float(min(bb(j)[1]-bb(j)[0]))
            elif g < .5: w = near(A, B, g); dp = 0.
            else: continue
            R_.append(dict(a=a, b=b, gap=round(float(g), 3), overlap_mm3=round(vol, 3), overlap_thick=round(dp, 3), at=w)); print(R_[-1], flush=True)
    json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), iface=IF['made'], parts=N, pairs=R_), open(OUT/'fit_set.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1)
