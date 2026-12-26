"""움직이는 것의 남는 틈 (mm) -> out/gaps.json.  GB=2.5 python ../runjob.py 13 gaps.py   다리·배터리 = 진짜 부품 그물, 붐 접기 = ../../real.bin (0.04 mm 안에서 줄인 그물)"""
from check import *; import legparts as LG
O = {}; mg = lambda a, b, r=40.: round(float(a.min_gap(b, r)), 2)
def legs():
    k, o = LG.Q['stop'], LG.Q['pom']; hs = LG.H['stroke']+LG.H['crush']
    for i, c in enumerate('FR'):
        T_ = LG.tubes(i); C, F_, u, Ln = LG.axis(i); e = Ln-LG.TU['leg_h']; w = e-LG.Q['bush']['L']-k['oring']-.1; pom = LG.TU['rod_s0']+o['L']-o['lip']; r = T_['멈춤고리']
        q = {'멈춤 고리 길이': k['L'], '고리 옆 ↔ 다리관 속 (한쪽)': (LG.H['leg'][1]-k['OD'])/2, '고리 위 끝 ↔ POM 고리': round(w-k['L']-pom, 1), '고리 위 끝, 끝까지 눌림 (63+12) ↔ 다리관 위 끝': round(w-k['L']-hs-LG.TU['leg_s0'], 1), '부싱이 봉에 닿는 곳 ↔ 봉 위 끝 (물림)': round(e-LG.TU['rod_s0'], 1)}
        q['고리 ↔ 다리관, 누름 0..75 가장 좁은 곳 (그물)'] = min(mg(r.translate(tuple(-u*s)), T_['다리관']) for s in np.linspace(0, hs, 16)); q['겹침 mm3, 누름 0..75'] = round(max(ov(r.translate(tuple(-u*s)), T_[n]) for s in np.linspace(0, hs, 16) for n in ('다리관', '부싱')), 2)
        B8 = load('B8'+c); q['다리관 ↔ B8'] = mg(T_['다리관'], B8); q['꺾쇠 ↔ B8'] = mg(load('B9'+c), B8); O['다리 '+c] = q
def battery():
    b = comps()['battery']; S = {n: load(n) for n in ('B1', 'B2', 'CF', 'CR')}; S.update(B8F=both(load('B8F')), B8R=both(load('B8R')), 스파=carbon()['SPAR'], 핀=carbon()['PIN'])
    O['배터리 들기 0..60'] = {n: min((mg(b.translate((0, 0, float(z))), m), int(z)) for z in range(0, 61, 3)) for n, m in S.items()}
def fold():
    R_ = json.loads((CT/'real_data.js').read_text(encoding='utf8').strip()[len('window.REAL='):-1])['parts']; B = (CT/'real.bin').read_bytes(); M = {}
    for p in R_:
        v = np.frombuffer(B, np.uint16, p['nv']*3, p['off']).reshape(-1, 3)*p['q']+p['lo']; o = p['off']+-(-p['nv']*6//4)*4+p['nv']*4; f = np.frombuffer(B, np.uint32 if p['big'] else np.uint16, p['nt']*3, o).reshape(-1, 3).astype(int); w = np.round(v, 3); _, i, j = np.unique(w, axis=0, return_index=True, return_inverse=True); f = j.ravel()[f]; f = f[(f[:, 0] != f[:, 1]) & (f[:, 1] != f[:, 2]) & (f[:, 2] != f[:, 0])]
        m = Manifold(m3.Mesh(v[i].astype(np.float32), f.astype(np.uint32), tolerance=.02)); M[p['k']] = (p, m) if m.status() == m3.Error.NoError and not m.is_empty() else (p, Manifold.hull_points(v))
    rz = lambda m, x, y, a: m.translate((-x, -y, 0)).rotate((0, 0, a)).translate((x, y, 0)); mov = {k: q for k, q in M.items() if q[0].get('fold')}; near = ('BOOM_M', 'JS_', 'JR_', 'JM_', 'BSLV'); fx = {k: m for k, (p, m) in M.items() if k not in mov and p['grp'] != 'wire' and not k.startswith(near)}; bbx = lambda m: np.array(m.bounding_box())
    def pos(k, a):
        p, m = mov[k]; f = p['fold']
        if len(f) > 3 and f[3] is not None: m = rz(m, f[3], f[4], a)
        return rz(m, f[0], f[1], f[2]*a)
    def best(A, B_, r):
        w = (r, '', '')
        for a, m in A.items():
            x = bbx(m)
            for b, n in B_.items():
                y = bbx(n)
                if (x[:3] > y[3:]+w[0]).any() or (y[:3] > x[3:]+w[0]).any(): continue
                g = mg(m, n, w[0])
                if g < w[0]: w = (g, a, b)
        return w
    for side in ('앞', '뒤'):
        K = [k for k in mov if f'_{side}' in k and not k.endswith('_L')]; body = [k for k in K if not k.startswith('PROP')]; pr = [k for k in K if k.startswith('PROP')]; r = []
        for a in range(10, 91, 10): r.append((*best({k: pos(k, a) for k in body}, fx, 60.), a))
        O[f'붐 접기 {side}: 붐·모터 (10..90도)'] = min(r); O[f'붐 접기 {side}: 붐·모터 (다 접음)'] = r[-1]; O[f'붐 접기 {side}: 프롭 (다 접음, 가로로)'] = best({k: pos(k, 90) for k in pr}, fx, 60.)
        n6 = {k: m for k, m in fx.items() if k.startswith(('B8', 'B9', 'B7', '다리관', '봉', 'HBAR', 'HBIN', 'B10', 'B11'))}; O[f'붐 접기 {side}: 다리·B7·B8·B9 까지 (10..90도)'] = min((*best({k: pos(k, a) for k in K if a == 90 or k in body}, n6, 200.), a) for a in range(10, 91, 10))
    al = {k: pos(k, 90) for k in mov}; gr = lambda s, q: {k: m for k, m in al.items() if f'_{s}' in k and k.endswith('_L') == q}; O['접은 붐끼리 (앞뒤 / 좌우)'] = [best(gr('앞', False), gr('뒤', False), 100.), best(gr('앞', False), gr('앞', True), 100.), best(gr('뒤', False), gr('뒤', True), 100.), best(gr('앞', False), gr('뒤', True), 100.)]
def fill():      # 뒤 볼트 (x 344) 머리 위를 채운 살이 다른 것과 떨어진 거리
    f = LG.Q['fill']; m = load('B7R')^both(box((f['x'][0], 25, f['z'][0]-2), (f['x'][2]+1, 70, f['z'][2]+1))); T_ = {k: both(v) for k, v in LG.tubes(1).items()}; u = LG.axis(1)[2]; hs = LG.H['stroke']+LG.H['crush']; q = {n: mg(m, load(n)) for n in ('B1', 'B2', 'B3', 'CF', 'CR')}
    q.update({'다리 (다 펴짐)': min((mg(m, v, 150.), k) for k, v in T_.items()), '다리 (끝까지 75 눌림)': min((mg(m, both(LG.tubes(1)[k].translate(tuple(-u*hs))), 150.), k) for k in ('봉', '글라이드', '발핀')), '꺾쇠': mg(m, both(load('B9R')), 150.), '안장 볼트 자리 z': f['z']}); O['B7R 채운 살 (x 322~351)'] = q
if __name__ == '__main__':
    for f in (legs, fill, battery, fold): f()
    for k, v in O.items(): print(k, v)
    json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), iface=IF['made'], gaps=O), open(OUT/'gaps.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1, default=float)
