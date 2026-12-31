"""속 받침 부품 전체를 진짜 G-code 로 입체 풀이.  python part_fe.py 만들기 칸 [부품 ...] -> out/_part_*.npz (3mf 를 읽음)   python part_fe.py 풀기 칸 [부품 ...] -> out/part_fe.json
E7: 플러그 자리 전체를 위에서 60 N (strength.py 와 같은 힘), 다리 밑과 옆판에 붙는 벽을 고정. E6: 한쪽 끝을 5 N (손끝 0.5 kg), 관에 닿는 면 고정. B5: 배터리 착지 힘을 바닥판에, 나사 구멍 둘레 고정
평균 = 반지름 1 mm 공 (기준 1.7), 한 칸 = 0.6 mm 안팎 (기준 1.2). 세기 가정: 당김 20, 층 사이 11.4 MPa. 재 본 적 없음"""
import sys, json, time, datetime, hashlib, numpy as np; from body_lib import *; from scipy import ndimage as nd; from scipy.signal import fftconvolve as fc
PL = '12_속받침_새'
def make(h, ns):
    import gcode_vox as G, slice_all as SA
    for n in ns:
        pl = '10_받침_둘' if n in ('E8', 'E9') else PL; D, lo, _ = G.vox(pl, n, h); R = np.vstack([SA.posem(n), [0, 0, 0, 1]]); np.savez_compressed(OUT/f'_part_{n}_{h:g}.npz', D=D.astype(np.float32), lo=lo, inv=np.linalg.inv(R)[:3], sha=hashlib.sha256((HERE/f'3mf/{pl}.3mf').read_bytes()).hexdigest()); print(n, D.shape, '채움 g', round(float(D.sum()*h**3*RHO), 2), 'CAD g', round(load(n).volume()*RHO, 2), '찬 칸', int((D > .3).sum()), flush=True)
def bc(n, B, h):      # 비행기 좌표 B 의 칸 -> (고정 칸, 누르는 칸, 힘 xyz, 말)
    import mounts as M
    x, y, z = B.T
    if n[:2] == 'E7':
        c, d = M.PK['xt90']['c'], M.PK['xt90']['d']; yo = -(IF['keel']['y']+IF['keel']['t']/2+2.95); key = np.round(x/h).astype(int)*100000+np.round(y/h).astype(int); o = np.lexsort((z, key)); _, i = np.unique(key[o], return_index=True); low = np.full(len(z), 1e9); low[o] = np.repeat(z[o][i], np.diff(np.r_[i, len(z)])); fix = ((y < c[1]-d[1]/2+14) & (z < low+1.6*h) & (low < 65)) | (y > yo-.1-1.1*h)
        if n != 'E7':      # E7뽑기 = 플러그를 뽑으며 끈이 살대 밑을 위로 당김. E7뽑기벽 = 발의 풀이 다 떨어지고 벽만 남은 것 (참고)
            if n.endswith('벽'): fix &= y > yo-.1-1.1*h
            tie = np.any([(y > c[1]+a) & (y < c[1]+a+4) for a in (-8, 1)], 0); bot = tie & (z > 70) & (np.minimum(np.abs(x-c[0]+12), np.abs(x-c[0]-12)) < 6.6); bot &= z < z[bot].min()+.9*h; return fix, bot, (0, 0, 60.), '뽑을 때 위로 60 N (가정), 고정: '+('옆판 벽만' if n.endswith('벽') else '옆판 벽과 두 발')
        return fix, z > z.max()-.9*h, (0, 0, -60.), '위에서 60 N'
    if n[:2] in ('E2', 'E4', 'E5', 'E8', 'E9'):      # 가벼운 받침: 전장 150 g (넉넉) 이 7.5 g 로 윗면을 옆 (y, x) 또는 위로 당김. 배 껍질에 닿는 밑면만 고정
        key = np.round(x/h).astype(int)*100000+np.round(y/h).astype(int); o = np.lexsort((z, key)); _, i = np.unique(key[o], return_index=True); low = np.full(len(z), 1e9); low[o] = np.repeat(z[o][i], np.diff(np.r_[i, len(z)])); fix = (z < low+1.1*h) & (low < z.max()-8); w = n[2:] or '옆'; return fix, z > z.max()-.9*h, dict(옆=(0, 11., 0), 앞뒤=(11., 0, 0), 위=(0, 0, 11.))[w], f'전장 150 g x 7.5 g, 윗면을 {w}'
    if n == 'E6':
        t = next(t for t in IF['tubes'] if t['k'] == 'TAIL'); a, b = np.array(t['a'], float), np.array(t['b'], float); u = (b-a)/np.linalg.norm(b-a); r = np.linalg.norm(np.cross(B-a, u), axis=1); return (r < t['OD']/2+.2+1.1*h) & (np.abs(y) < 8), (z > z.max()-.9*h) & (y > 7), (0, 0, -5.), '한쪽 끝 5 N'
    T = M.tray_T(); q = (B-T[:, 3])@T[:, :3]; Y1 = IF['keel']['y']-IF['keel']['t']/2-.05; fix = np.zeros(len(x), bool)
    for H_ in IF['keel']['holes']:
        if H_['k'].startswith(('앞다리', 'L 발 앞')): fix |= (np.hypot(x-H_['x'], z-H_['z']) < 2.9) & (np.abs(y) > Y1-.9)
    W = .74;      # 배터리 617 g (판매처) 과 740 g 가운데 무거운 쪽
    return fix, (np.abs(q[:, 2]-1) < .9*h) & (np.abs(q[:, 1]) < 26), tuple(-T[:, 2]*W*9.81*7.5), f'배터리 {W} kg 이 7.5 g'
def solve(n, h):
    import neck_fe as N_; N_.q = h; K_, CB = N_.Ke(); K_ = K_; t0 = time.time(); Z = np.load(OUT/f'_part_{n[:2]}_{h:g}.npz'); D = np.minimum(Z['D'], 1.); S = D > .3; L, k = nd.label(S); S = L == np.bincount(L.ravel())[1:].argmax()+1; I = np.argwhere(S); E = D[S]; P = Z['lo']+(I+.5)*h; B = P@Z['inv'][:, :3].T+Z['inv'][:, 3]
    N = np.array(S.shape)+1; cor = np.array([(a, b_, c) for a in (0, 1) for b_ in (0, 1) for c in (0, 1)]); q = I[:, None]+cor; un, el = np.unique(q[..., 0]*N[1]*N[2]+q[..., 1]*N[2]+q[..., 2], return_inverse=True); el = el.reshape(-1, 8); nn = len(un); dof = (3*el[:, :, None]+np.arange(3)).reshape(-1, 24)
    fx, ld, F_, say = bc(n, B, h); fr = np.ones(3*nn); fr[(3*el[fx][:, :, None]+np.arange(3)).ravel()] = 0; f = np.zeros(3*nn); F_ = Z['inv'][:, :3].T@np.array(F_, float); g_ = el[ld].ravel(); [np.add.at(f, 3*g_+j, F_[j]/len(g_)) for j in range(3)]; f *= fr; assert fx.sum() and ld.sum()
    A = lambda u: np.bincount(dof.ravel(), ((u[dof]@K_)*E[:, None]).ravel(), 3*nn)*fr; dg = np.bincount(dof.ravel(), np.outer(E, np.diag(K_)).ravel(), 3*nn); u = np.zeros(3*nn); R = f.copy(); z = R/dg; p = z.copy(); rz = R@z
    for it in range(40000):
        Ap = A(p); a = rz/(p@Ap); u += a*p; R -= a*Ap
        if np.linalg.norm(R) < 1e-5*np.linalg.norm(f): break
        z = R/dg; rn = R@z; p = z+rn/rz*p; rz = rn
    sg = u[dof]@CB.T; G = lambda v: (lambda a: (a.__setitem__(S, v), a)[1])(np.zeros(S.shape)); m = int(np.ceil(1/h)); ball = (sum(a**2 for a in np.meshgrid(*[np.arange(-m, m+1)*h]*3, indexing='ij')) <= 1.0001).astype(float); w3 = max(1, round(.6/h)); cub = np.ones((w3 | 1,)*3) if h < .35 else np.ones((1, 1, 1)); far = nd.distance_transform_edt(~G(1.*fx).astype(bool))[S]*h > 1.2; r = {}
    for nm, k in (('평균', ball), ('한칸', cub)):
        w = np.maximum(fc(G(E), k, 'same'), 1e-3)[S]; q = np.stack([fc(G(E*sg[:, j]), k, 'same')[S]/w for j in range(6)], 1); T = np.zeros((len(q), 3, 3)); T[:, 0, 0], T[:, 1, 1], T[:, 2, 2] = q[:, :3].T; T[:, 0, 1] = T[:, 1, 0] = q[:, 3]; T[:, 1, 2] = T[:, 2, 1] = q[:, 4]; T[:, 0, 2] = T[:, 2, 0] = q[:, 5]; s = np.stack([np.linalg.eigvalsh(T)[:, 2]/20, q[:, 2]/11.4], 1)*far[:, None]; i, j = np.unravel_index(s.argmax(), s.shape); r[nm] = [round(float(1/s[i, j]), 2), ('당김', '층 사이')[j], B[i].round(1).tolist()]
    r.update(하중=say, 칸=h, 칸수=len(I), 버린_칸=int((D > .3).sum()-len(I)), 고정=int(fx.sum()), 누름=int(ld.sum()), 번=it, 처짐_mm=round(float(np.linalg.norm(u.reshape(-1, 3), axis=1).max()/2300), 3), sha=str(Z['sha']), made=datetime.datetime.now().isoformat(timespec='seconds')); print(n, r, f'{time.time()-t0:.0f}s', flush=True); return r
if __name__ == '__main__':
    h = float(sys.argv[2]); ns = sys.argv[3:] or ['E7', 'E7뽑기', 'E7뽑기벽', 'E6', 'B5']
    if sys.argv[1] == '만들기': make(h, [n for n in ns if len(n) == 2])
    else:
        F_ = OUT/'part_fe.json'
        for n in ns: r = solve(n, h); J = json.load(open(F_, encoding='utf8')) if F_.exists() else {}; J[f'{n}_{h:g}'] = r; json.dump(J, open(F_, 'w', encoding='utf8', newline='\n'), ensure_ascii=False, indent=1)
