"""뒷발 볼트가 끊기는 힘 (510 N) + 꼬리 힘에서 C45 나사 둘레의 살. c45_crack.py 가 저장한 응력 (out/c45s_이름_경우.npz) 을 읽음. python c45_foot.py 이름...
c45_crack.py 의 살 값은 나사 바로 둘레를 빼므로 (인서트 값으로만 봄) 여기서 따로 봄: 인서트 겉 (반지름 2.3) 밖의 꽉 찬 칸, 진짜 2 mm 상자 평균 (겹친 부피로 무게, 살이 60 % 넘게 찬 상자만). 여유 = 20 / 당김 (누름), 11.4 / 층 당김 (x)."""
import sys, json, numpy as np; from pathlib import Path; H = Path(__file__).parent; Q = json.loads((H/'params.json').read_text(encoding='utf8'))['c45']
def ring(c, s, em, h, sx, sz, q, r0=2.3):
    k = (em > 0) & (np.hypot(c[:, 0]-sx, c[:, 2]-sz) < 9) & (c[:, 1]*q > 14); c, s, e = c[k], s[k], em[k]; r = np.hypot(c[:, 0]-sx, c[:, 2]-sz); g = (e == 1) & (r > r0+h/2); best = dict(pull=(0,), push=(0,), layer=(0,)); cell = dict(pull=(0,), push=(0,), layer=(0,))
    T = lambda v: np.array([[v[0], v[3], v[5]], [v[3], v[1], v[4]], [v[5], v[4], v[2]]])
    def put(d, v, p):
        w = np.linalg.eigvalsh(T(v))
        for n, t in (('pull', w[2]), ('push', -w[0]), ('layer', v[0])):
            if t > d[n][0]: d[n] = (float(t), [round(float(a), 1) for a in p])
    for j in np.nonzero(g & (r < 6))[0]: put(cell, s[j], c[j])
    for x in np.arange(sx-5, sx+5.01, .5):
        for z in np.arange(sz-5, sz+5.01, .5):
            if not 2.3 < np.hypot(x-sx, z-sz) < 6: continue
            for y in np.arange(15, 27.01, .5):
                p = np.array([x, y*q, z]); w = np.prod(np.clip(np.minimum(c+h/2, p+1)-np.maximum(c-h/2, p-1), 0, None), 1)*g
                if w.sum() > .6*8: put(best, (s*w[:, None]).sum(0)/w.sum(), p)
    f = lambda d: {n: dict(MPa=round(t[0], 1), 여유=round((11.4 if n == 'layer' else 20)/max(t[0], 1e-6), 2), 자리=t[1:]) for n, t in d.items()}
    return dict(평균2=f(best), 한칸=f(cell))
if __name__ == '__main__':
    for n in sys.argv[1:]:
        d = json.loads((H/f'out/c45k_{n}.json').read_text(encoding='utf8')); O = {}
        for r in d['rows']:
            D = np.load(H/f'out/c45s_{n}_{r["case"]}.npz'); c, s, em = D['c'], D['s'], D['em']; O[r['case']] = {f'{x:g},{q}': ring(c, s, em, r['h'], x, z, q) for x, z in Q['screws'] if x > 260 for q in (1, -1)}
            print('==', n, r['case'], 'M', r['M'], '살', r['pla2'], r['pla2_at'], '칸', r['pla_cell'], r['pla_at'], '층', r['layer2'], r['layer_cell'], '인서트', r['insert'], '풀', r['soft_tube'], r['soft_cheek'], r['last_change'], '핀', [(p['M_Nm'], p['V']) for p in r['pins']], '판핀', r['plate_pin_xz'], '관', r['tube_x_MPa'])
            print('  나사', [t for t in r['screws'] if t[0] > 260])
            for k, v in O[r['case']].items(): print('  ', k, {a: {b: (t['여유'], t['자리']) for b, t in w.items()} for a, w in v.items()})
        d['나사_둘레'] = O; (H/f'out/c45k_{n}.json').write_text(json.dumps(d, ensure_ascii=False, indent=1), encoding='utf8')
