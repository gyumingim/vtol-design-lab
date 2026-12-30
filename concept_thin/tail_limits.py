"""80 km/h 용 꼬리 합격선 고르기: 합격선을 겨우 지키고 재는 오차까지 나쁜 쪽일 때, 독립 검사의 넓은 범위에서 가장 낮은 떨림 속도. 계산만, 잰 것 없음.
python tail_limits.py 식 표본 [이름 앞글자..]   식 = 내 (flutter.py) 또는 감사 (독립 검사의 tf.py 가 옆에 있을 때) -> tail_limits_<식>.json
잰 값 -> 스프링: 누름 1.6 mm = 1.5 N·m/rad (반비례), 뿌리 N·m/rad = 490/mm, 껍질 몫: 1/mm = .0046+.065 f (36 mm .35, 27 mm .5, 48 mm .25)"""
import sys, json, inspect, datetime, pathlib, numpy as np
ERR = dict(누름=.2, 무게중심=1., 뿌리=1., 껍질=1.)      # 재는 오차 mm
C = {      # 이름: 누름, 무게중심, 뿌리, 껍질 (합격선 mm)
'a 지금': (1.6, 18, 5.0, 36),
'b 중심 16': (1.6, 16, 5.0, 36),
'c 중심 17, 껍질 27': (1.6, 17, 5.0, 27),
'd 중심 17, 뿌리 4, 껍질 27': (1.6, 17, 4.0, 27),
'e 중심 17, 뿌리 3, 껍질 27': (1.6, 17, 3.0, 27),
'f 중심 17, 뿌리 3, 껍질 24': (1.6, 17, 3.0, 24),
'g 중심 17, 뿌리 4, 껍질 21': (1.6, 17, 4.0, 21),
'h 중심 17, 뿌리 3, 껍질 21': (1.6, 17, 3.0, 21),
'i 중심 16, 뿌리 3, 껍질 27': (1.6, 16, 3.0, 27),
'j 중심 17, 뿌리 3, 껍질 27, 누름 1.4': (1.4, 17, 3.0, 27),
'k 중심 17, 뿌리 3, 껍질 24, 누름 1.4': (1.4, 17, 3.0, 24),
'l 중심 17, 뿌리 2.5, 껍질 24': (1.6, 17, 2.5, 24),
'm 중심 17, 뿌리 3, 껍질 21, 누름 1.8': (1.8, 17, 3.0, 21),
'n 중심 16, 뿌리 2, 껍질 18, 누름 1.8': (1.8, 16, 2.0, 18)}
def true(c, err=True): e = ERR if err else dict.fromkeys(ERR, 0.); p, g, r, s = c; return dict(kr=1.5*1.6/(p+e['누름']), rc=(g+e['무게중심'])*1e-3, kt=490/(r+e['뿌리']), tors=(1/(s+e['껍질'])-.0046)/.065)
RG = lambda t, wide=False: dict(E=(55, 75), G=(3, 7), tors=(t['tors'], 1.5), Es=(1.8, 3.2), share=(.3, 1.), ea=(.28, .50 if wide else .45), kb=(60, 1200), kt=(t['kt'], 1600), ky=(1100, 12000), kroll=(300, 3000), cla=(.75, 1.), z=(.002 if wide else .003, .02), rc=(.013, t['rc']), mr=(.9, 1.065), mpan=(.9, 1.1), kr=(t['kr'], 4.))
KM = dict(E='E관', G='G관', tors='비틀림배수', Es='껍질휨E', share='껍질휨몫', ea='탄성축', kb='판굽힘스프링', kt='판비틀림스프링', ky='몸통굽힘스프링', kroll='몸통비틀림스프링', cla='양력기울기', z='감쇠', rc='러더무게중심', kr='러더스프링', mr='mr', mpan='mpan')
LOG = {'kb', 'kt', 'ky', 'kroll', 'kr'}
def engine(nm):
    if nm == '감사': import tf; V = np.r_[np.arange(12, 56, 2.), 62, 70]; return lambda p, sym: min(tf.flutter(p, sym, V)[0], 300.)
    import flutter as T; s = inspect.getsource(T.tail).replace('def tail(', 'def tail3(')
    for a, b in (('mr = .0263', "mr = .0263*p['mr']"), ('.204, .0507,', ".204, .0507*p['mpan'],"), ('.36, .0341,', ".36, .0341*p['mpan'],")): assert s.count(a) == 1, a; s = s.replace(a, b)
    exec(s, T.__dict__); return lambda p, sym: min(float(T.tail3({KM[k]: v for k, v in p.items()}, '대칭' if sym else '반대칭')[0])*3.6, 300.)
SEED = [dict(E=55., G=3., Es=3.2, share=1., ea=.45, kb=570., ky=1100., kroll=1969., cla=1., z=.003, mpan=1.06), dict(E=75., G=3., Es=3.2, share=1., ea=.45, kb=1200., ky=1638., kroll=1969., cla=1., z=.003, mpan=.9), dict(E=67., G=3., Es=1.8, share=.3, ea=.45, kb=728., ky=1100., kroll=1363., cla=1., z=.003, mpan=.98)]
def low(F, t, sym, n, wide=False):
    R = RG(t, wide); rs = np.random.default_rng(3); H = lambda s: dict({k: float(np.clip(v, *R[k])) for k, v in s.items()}, tors=R['tors'][0], kt=R['kt'][0], kr=R['kr'][0], rc=R['rc'][1], mr=1.065)
    P = [H(dict(s, z=0., ea=1.)) for s in SEED]+[{k: float(np.exp(rs.uniform(np.log(l), np.log(h)))) if k in LOG else float(rs.uniform(l, h)) for k, (l, h) in R.items()} for _ in range(n)]
    P[3+n//2:] = [H(dict(p, tors=0, kt=0, kr=0, rc=1, mr=1)) for p in P[3+n//2:]]; v = np.array([F(p, sym) for p in P]); best = (1e9, None)
    for i in sorted({0, 1, 2, *np.argsort(v)[:4]}):
        p, b = dict(P[i]), v[i]
        for _ in range(4):
            b0 = b
            for k, (l, h) in R.items():
                for x in {l, h, (l*h)**.5 if k in LOG else (l+h)/2, *np.clip((p[k]*.92, p[k]*1.08), l, h)}:
                    q = dict(p, **{k: float(x)}); u = F(q, sym)
                    if u < b-.02: b, p = u, q
            if b0-b < .3: break
        if b < best[0]: best = (b, p)
    return round(float(best[0]), 1), {k: round(v, 4) for k, v in best[1].items()}
if __name__ == '__main__':
    e, n = sys.argv[1], int(sys.argv[2]); F = engine(e); f = pathlib.Path(__file__).with_name(f'tail_limits_{e}.json'); O = json.load(open(f, encoding='utf8')) if f.exists() else {}
    for k, c in C.items():
        if sys.argv[3:] and k[0] not in sys.argv[3:]: continue
        t = true(c); a, at = low(F, t, True, n); O[k] = dict(limits=c, true={q: round(v, 4) for q, v in t.items()}, sym=a, at=at)
        if sys.argv[3:]: O[k].update(anti=low(F, t, False, n)[0], beyond=low(F, t, True, n, True)[0], no_read_error=low(F, true(c, False), True, n)[0])
        print(k, {q: v for q, v in O[k].items() if q != 'at'}, O[k]['at'], flush=True); O['made'] = datetime.datetime.now().isoformat(timespec='seconds'); json.dump(O, open(f, 'w', encoding='utf8'), ensure_ascii=False, indent=1)
