"""경우마다 '같은 순간' 의 클램프 힘 짝 (12-26): 좌우 볼트 당김 (y), 핀이 몸통 벽에 주는 힘 (x, z), 뿌리 판이 벽을 미는 힘 (자리마다). 스파 붙음 / 미끄러짐, 뿌리 틈 0 / 0.2 mm.
python tools/clamp_pairs.py <VAR> [내보내기] -> results_2m/clamp_pairs.json, .csv.  FEA_CLAMP=단단함,처음 힘 (예: 70.2,105). fea_body 와 같은 식 (root_contact.solve) 이고 옆벽 무름은 그 VAR 풀이에서 잰 값. 몸통을 다시 안 풂.
내보내기: 온몸통 3 mm 변위에서 클램프 벽 상자 (x 200~312, 옆벽 |y| 33~53, z 0~93) 의 칸과 그 안에 걸린 힘 -> $FEA_WORK/clampbox_<VAR>.pkl {쪽: dict(names, U={'A': (경우, 마디, 3)}, g=dict(lo, h, D, ck, con, cx))}, 힘 = {경우: (자리, 힘)}. fea_wing_box 의 sub 와 같은 꼴."""
import os, sys, json, glob, pickle, hashlib, datetime, csv, numpy as np; VAR, *OP = sys.argv[1:]; sys.argv = ['x', '3', '--var='+VAR]
import fea_body as B, root_contact as RC, fea_global as FG, fea_grid as Q, snap_land; from fea_body import C; W = C.WORK; B.D['names'] = FG.names(); print('클램프 단단함 N/mm, 처음 힘 N', RC.KJ, RC.P0)
g = B.grid(3.); PT = B.PT = RC.patches(g, B.G, B.P['CP']); B.RC = RC; key = hashlib.sha256('무름'.encode()).hexdigest()[:20]+'.pkl'; fs = sorted(glob.glob(str(W/f'ck_{VAR}_3.0_*'/key)), key=os.path.getmtime); assert fs, '옆벽 무름 없음'; AL = pickle.load(open(fs[-1], 'rb')); print('옆벽 무름', fs[-1])
snap_land.bodycases(B.D, FG.model()[0], B); CS = [k for k in B.D['cases'] if '순간' in k and '[' not in k]; print('경우', len(CS)); bms = {'붙음': RC.beam(), '미끄러짐': RC.beam(True)}; T = []
for k in CS:
    L = RC.forces(B.D, k, B.SNAP.get(k))
    for sp, bm in bms.items():
        for gap in (0., .2):
            lk, N, re = RC.solve(bm, PT, AL, L, gap=gap)
            for s in (1, -1): F, M = lk[('f', 266), ('pin', s)]; pl = {p[0]: round(float(n), 1) for p, n in zip(PT, N) if p[1] == s and p[0] != '클램프'}; T.append(dict(경우=k, 스파=sp, 뿌리틈=gap, 쪽='오른쪽 +y' if s > 0 else '왼쪽 -y', 볼트당김N=round(float(sum(n for p, n in zip(PT, N) if p[1] == s and p[0] == '클램프')), 1), 핀x=round(float(F[0]), 1), 핀z=round(float(F[2]), 1), 핀옆힘N=round(float(np.hypot(F[0], F[2])), 1), 뿌리판합N=round(sum(pl.values()), 1), 뿌리판={a: b for a, b in pl.items() if b > .5}))
o = C.ROOT/'results_2m/clamp_pairs'; o.with_suffix('.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 뜻=__doc__, 클램프=[RC.KJ, RC.P0], 표=T), ensure_ascii=False, indent=0), encoding='utf8')
with open(o.with_suffix('.csv'), 'w', newline='', encoding='utf-8-sig') as f: w = csv.writer(f); h = [a for a in T[0] if a != '뿌리판']; w.writerow(h+['뿌리판']); w.writerows([[t[a] for a in h]+[' '.join(f'{a}:{b}' for a, b in t['뿌리판'].items())] for t in T])
for nm, f_ in (('볼트 당김', lambda t: t['볼트당김N']), ('핀 옆힘', lambda t: t['핀옆힘N']), ('뿌리 판 합', lambda t: t['뿌리판합N']), ('당김과 옆힘 (제곱합)', lambda t: np.hypot(t['볼트당김N'], t['핀옆힘N']))):
    for t in sorted(T, key=f_)[::-1][:4]: print('짝 |', nm, '|', t['경우'], '|', t['스파'], '틈', t['뿌리틈'], t['쪽'], '| 당김', t['볼트당김N'], '핀 x z', t['핀x'], t['핀z'], '옆', t['핀옆힘N'], '| 뿌리 판', t['뿌리판합N'], t['뿌리판'])
if OP:
    z = np.load(W/f'u_{VAR}_온몸통_3.0.npz', allow_pickle=True); assert np.allclose(z['X'], g.X); nm = [str(x) for x in z['names']]; U = z['U']; g.bms = None; out = dict(뜻=__doc__, 힘={}, 클램프=[RC.KJ, RC.P0]); PLS = B.PLT.saved(VAR) or {}
    for sn, s in (('오른쪽 +y', 1), ('왼쪽 -y', -1)):
        y = s*g.cx[:, 1]; c = np.where((g.cx[:, 0] > 200-4.5) & (g.cx[:, 0] < 312+4.5) & (y > 33-4.5) & (y < 53+4.5) & (g.cx[:, 2] < 93+4.5))[0]; n, inv = np.unique(g.con[c], return_inverse=True); out[sn] = dict(names=nm, U={'A': U[:, n].astype(np.float32)}, X=g.X[n], g=dict(lo=g.lo, h=g.h, D=g.D, ck=g.ck[c], con=inv.reshape(len(c), 20), cx=g.cx[c]))
    for k in nm:      # 힘: fea_body 와 같은 순서로 다시 만듦
        q = k.split(' [판')[0]; b = q.replace(' [미끄러짐]', '')
        if q != b and q not in B.D['cases']: B.D['cases'][q] = dict(B.D['cases'][b]); B.SNAP[q] = B.SNAP[b]
        lk, N, _ = RC.solve(bms['미끄러짐' if q != b else '붙음'], PT, AL, RC.forces(B.D, q, B.SNAP.get(q))); d = B.D['cases'][q]; d['link'] = {**d['link'], **lk}; d['side'] = N; B.o.clear(); g.rec = []; B.loads(g, q); r = list(g.rec); g.rec = None; k in PLS and r.append((PLS[k]['pts'], PLS[k]['f'])); p, f = Q.pack(r); m = (p[:, 0] > 200) & (p[:, 0] < 312) & (np.abs(p[:, 1]) > 33) & (p[:, 2] < 93); out['힘'][k] = (p[m], f[m])
    pickle.dump(out, open(W/f'clampbox_{VAR}.pkl', 'wb')); print('내보냄', len(nm), '경우')
