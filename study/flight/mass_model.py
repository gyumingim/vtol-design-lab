"""무게·무게중심·관성: 부품표 (옆 저장소 results_2m/cg_2m.json) -> 점 무게. 자리 규칙은 legs/tools/fea_global.masses 와 같은 값을 다시 씀.
좌표: 페이지 (x 뒤로, 코끝 = -63.75 mm, y 오른쪽, z 위, 배 밑 0). 결과 = 몸축 FRD (x 앞, y 오른쪽, z 아래), 원점 = 무게중심, kg m^2.
python mass_model.py  -> inputs/mass_items.json (부품표 사본) + results/mass.json"""
import json, re, pathlib, datetime, hashlib, numpy as np
H = pathlib.Path(__file__).resolve().parent; LEGS = H.parents[2]/'vtol-design-lab-legs'; N0 = 63.75
YB, ZB, ZS, ZT, XS = 352.5, 51., 78., 46.5, 182.25      # 붐 y, 붐 z, 날개 z, 꼬리관 z, 스파 x
FEET = dict(x=(121., 284.), y=121.5, z=-125.75); LIFTX = (-194.775, 600.225)
def points(items, payload=0., px=202.5, nose_extra=0.):
    M = []
    def two(m, x, y, z): [M.append((x, s*y, z, m/2)) for s in (1, -1)]
    def wing(m, y0, y1, x, n=8):
        for y in y0+(np.arange(n)+.5)/n*(y1-y0): two(m/n, x, y, ZS-4)
    wl = {1: (41, 193.5), 2: (193.5, 369.3), 3: (369.3, 560), 4: (560, 780), 5: (780, 1000)}
    for it in items:
        n, m, x = it['n'], it['m']/1e3, it['x']-N0; w = re.match(r'출력 날개 (\d) ×2', n)
        if w: wing(m, *wl[int(w[1])], x)
        elif '에일러론 ×2' in n: wing(m, 552, 968, x)
        elif '에일러론 서보' in n: wing(m, 573, 600, x, 1)
        elif '속 보강관' in n: wing(m, 0, 250, XS)
        elif '날개 안쪽 스파' in n: wing(m, 0, 405, XS)
        elif '날개 바깥 스파' in n: wing(m, 409, 905, XS)
        elif '알루미늄 봉' in n: wing(m, 305, 505, XS, 4)
        elif '날개 속 전원선' in n or '조각 맞춤' in n: wing(m, 60, 330, x, 3)
        elif '피토' in n: M.append((x, 620, ZS, m))
        elif '다리' in n and '틀' in n:
            z = -60. if '받침' not in n and '카본관' in n else -35.; two(m, x, 100., z)
        elif '모터 받침 (붐' in n or '리프트 모터' in n or '리프트 프롭' in n: two(m, x, YB, ZB+(28 if '모터 MN' in n else 48 if '프롭' in n else 0))
        elif '붐 카본관' in n: [two(m/14, q, YB, ZB) for q in np.linspace(-200, 620, 14)]
        elif re.search('붐|리프트|관절|모터선|무게추', n): two(m, x, YB, ZB)
        elif 'V 꼬리 고정판' in n or 'V 판 카본관' in n or '러더베이터' in n or '힌지' in n or '꼬리 서보 KST' in n: [two(m/3, x, q*.743, ZT+q*.669) for q in (110, 190, 240)]
        elif '꼬리관 Ø22' in n: [M.append((q, 0, ZT, m/4)) for q in (510, 610, 710, 810)]
        elif '배터리 6S' in n or '몸통 1' in n or '몸통 2' in n or '몸통 3' in n: [M.append((x+q, s*22., (34. if '배터리' in n else 45.)+t, m/16)) for q in (-55, -18, 18, 55) for s in (1, -1) for t in (12., -12.)]
        else: M.append((x, 0, 12. if '타공판' in n else ZT if '꼬리' in n else 43.1 if re.search('앞 모터|프롭|스피너|코 ', n) else 45., m))
    if payload: M.append((px, 0, -40., payload)); M.append((202.5, 0, -2., .034))
    return np.array(M)
def props(P):
    m = P[:, 3]; c = (P[:, :3]*m[:, None]).sum(0)/m.sum(); d = (P[:, :3]-c)*1e-3*np.array([-1, 1, -1]); I = np.einsum('i,ij->', m, d**2)*np.eye(3)-np.einsum('i,ij,ik->jk', m, d, d); return m.sum(), c, I
def frd(p, c): return (np.array(p, float)-c)*1e-3*np.array([-1, 1, -1])
def items():
    f = H/'inputs/mass_items.json'; return json.loads(f.read_text(encoding='utf8'))['items']
if __name__ == '__main__':
    src = LEGS/'results_2m/cg_2m.json'; b = src.read_bytes(); it = json.loads(b)['items']
    (H/'inputs/mass_items.json').write_text(json.dumps(dict(made=datetime.datetime.now().isoformat(timespec='seconds'), src='vtol-design-lab-legs/results_2m/cg_2m.json', sha1=hashlib.sha1(b).hexdigest(), items=it), ensure_ascii=False, indent=0), encoding='utf8')
    R = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), src_sha1=hashlib.sha1(b).hexdigest(), 단위='kg, 페이지 mm, kg m^2 (FRD)')
    for nm, p in (('짐0', 0.), ('짐320', .32)):
        m, c, I = props(points(it, p)); R[nm] = dict(m=m, cg_page=c.tolist(), cg_nose=c[0]+N0, I=I.tolist()); print(nm, round(m, 3), c.round(2), round(c[0]+N0, 2)); print(I.round(4))
    (H/'results/mass.json').write_text(json.dumps(R, ensure_ascii=False, indent=1), encoding='utf8')
