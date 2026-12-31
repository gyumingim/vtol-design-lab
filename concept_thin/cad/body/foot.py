"""알루미늄 L 발 8개의 도면 -> foot/L발_도면.html (1:1 로 뽑아 붙이는 본), foot/L발_*.dxf, foot/L발.json. python foot.py
좌표: 밑판 (crown) 은 아래에서 본 그림, 다리 (leg) 는 바깥에서 본 그림. 오른쪽 것. 왼쪽은 거울"""
from body_lib import *; import legparts as LG; from legparts import FEET, FO; O_ = HERE/'foot'; O_.mkdir(exist_ok=True)
def geo(x):
    f = FEET[x]; n, t = LG.tilt(x); y1 = f['yo']+FO['gap']+FO['t']; r = np.array([f['hole'][0]-x, 0, f['hole'][1]-f['z']]); a = [(q-x)/t[0] for q in f['leg']]
    return dict(x=x, crown=round(y1-f['y0'], 1), bolt=round(y1-LG.YB, 2), hu=round(float(r@t), 2), hw=round(float(r@n), 2), top=round(float(r@n)+FO['leg_top'], 1), leg=[round(max(a[0], -FO['half']), 1), round(min(a[1], FO['half']), 1)], L=2*FO['half'], front=LG.front(x), t=FO['t'], g=round(LG.alfoot(x).volume()*2.7e-3, 2), tilt=f['a'])
G_ = {x: geo(x) for x in FEET}
def dxf(n, polys, circ):
    E = []; a = lambda *v: E.extend(map(str, v)); a(0, 'SECTION', 2, 'HEADER', 9, '$INSUNITS', 70, 4, 0, 'ENDSEC', 0, 'SECTION', 2, 'ENTITIES')
    for p in polys: a(0, 'POLYLINE', 8, 'CUT', 66, 1, 70, 1); [a(0, 'VERTEX', 8, 'CUT', 10, round(u, 3), 20, round(v, 3), 30, 0) for u, v in p]; a(0, 'SEQEND')
    [a(0, 'CIRCLE', 8, 'DRILL', 10, u, 20, v, 30, 0, 40, d/2) for u, v, d in circ]; a(0, 'ENDSEC', 0, 'EOF'); (O_/f'{n}.dxf').write_text('\n'.join(E)+'\n')
def cut(g):      # 다리 앞 아래 모서리 (안 자른 것은 네모)
    d = FO.get('diag', {}).get(f"{g['x']:g}"); a = g['leg'][0]
    if not d: return [(a, 3)]
    n, t = LG.tilt(g['x']); P = [((x_-g['x'])*t[0]+(z_-FEET[g['x']]['z'])*t[2], (x_-g['x'])*n[0]+(z_-FEET[g['x']]['z'])*n[2]) for x_, z_ in ((d[2], d[3]), (d[0], d[1]))]; (u0, v0), (u1, v1) = P; return [(a, v0), (u0+(3-v0)*(u1-u0)/(v1-v0), 3)]
def shapes(g, s=1):      # s = -1 왼쪽. 밑판: v = 다리 바깥 면에서 안쪽으로. 다리: v = 밑판 바닥에서 위로
    h = g['L']/2; a, b = g['leg']; F_ = g['front']; q = lambda P: [(s*u, v) for u, v in P]
    co = FO.get('corner', {}).get(f"{g['x']:g}"); return q(([(-F_, co[1]), (co[0]-F_, 0)] if co else [(-F_, 0)])+[(h, 0), (h, g['crown']), (-F_, g['crown'])]), [(0, g['bolt'], FO['tap'])], q([(-F_, 0), (h, 0), (h, 3)]+([(b, 3)] if b < h else [])+[(b, g['top']), (a, g['top'])]+([*cut(g), (-F_, 3)] if a > -F_ else [])), [(s*g['hu'], g['hw'], 3.0)]
def svg(P, C, w, h0, h1, cap):
    m = 6; H_ = h1-h0+2*m+5; o = f'<figure><svg width="{w+2*m}mm" height="{H_}mm" viewBox="{-w/2-m} {-h1-m} {w+2*m} {H_}">'; o += '<polygon points="'+' '.join(f'{u:.2f},{-v:.2f}' for u, v in P)+'"/>'
    for u, v, d in C: o += f'<circle cx="{u}" cy="{-v}" r="{d/2}"/><path d="M{u-4} {-v}h8M{u} {-v-4}v8"/>'
    return o+f'</svg><figcaption>{cap}</figcaption></figure>'
if __name__ == '__main__':
    H_ = ''
    for x, g in G_.items():
        for s, sn in ((1, '오른쪽'), (-1, '왼쪽')):
            P1, C1, P2, C2 = shapes(g, s); n = f"L발_x{x:g}_{'오른' if s > 0 else '왼'}"; dxf(n, [P1, [(u, v+30) for u, v in P2]], C1+[(u, v+30, d) for u, v, d in C2])
            H_ += f'<section><h3>x {x:g} {sn}</h3>'+svg(P1, C1, 2*g['front'], 0, g['crown'], f"밑판 (밑에서 봄). 폭 {g['crown']:g}. 나일론 구멍: 다리 바깥 면에서 <b>{g['bolt']:g}</b>, "+('길이의 한가운데' if g['front']*2 == g['L'] else f"뒤 끝에서 <b>{g['L']/2:g}</b> (앞이 더 김)"))+svg(P2, C2, 2*g['front'], 0, g['top'], f"다리 (바깥에서 봄). 높이 {g['top']:g}. M3 자리 (바닥에서 {g['hw']:g}, 가운데에서 {abs(g['hu']):g}) 는 참고: 판에 대고 뚫음")+'</section>'
    (O_/'L발_도면.html').write_text('<!doctype html><meta charset="utf-8"><title>안장 볼트 L 발 도면</title><style>body{font:14px/1.6 "Malgun Gothic",sans-serif;margin:24px;max-width:980px}section{display:inline-block;margin:0 18px 14px 0;vertical-align:top}h3{margin:6px 0}figure{margin:0 0 6px}figcaption{width:62mm;font-size:12px}svg *{fill:none;stroke:#111;stroke-width:.25}@media print{body{margin:8mm}}</style>'
    '<h1>안장 볼트 L 발 (알루미늄, 8개)</h1><p><b>아직 만들지 마세요.</b> 계산만 했고 검사와 시험이 남았습니다.</p>'
    '<p>재료: 알루미늄 ㄱ자 20 × 20 × 3 (6061-T6). 24 mm 로 6개, x 328 것은 36 mm 로 2개 자른다. 이 쪽을 <b>100 % 크기</b>로 뽑아 (자로 재서 24.0 인지 본다) 오려 붙이고 자른다. 왼쪽과 오른쪽은 거울이다.</p>'
    '<ol><li>밑판을 폭 그대로, 다리를 높이 그대로 줄로 간다. x 328 은 다리 앞쪽을 본대로 비스듬히 잘라 낸다 (C45 나사 머리 자리, 풀이 가장 힘 받는 모서리도 없앤다). 밑판 앞 바깥 모서리도 본대로 비스듬히 자른다 (몸통 뒤를 밀어 끼울 때 안 걸리게). 밑판 앞 끝의 윗모서리는 줄로 0.5 깎는다.</li><li>안쪽 구석이 둥글면 네모 줄로 각지게 간다. 옆판 아랫변이 밑판에 닿아야 한다.</li><li>밑판의 나일론 구멍: Ø3.3 을 곧게 뚫고 M4 탭을 낸다. 두께 3 mm 전체에 온전한 나사산이 나야 한다.</li><li>다리의 M3 구멍은 미리 뚫지 않는다. 옆판을 대고 발을 제자리에 물린 뒤 판의 구멍 (Ø3.4) 을 본으로 Ø3.0 을 뚫고, 떼어 내 Ø3.4 로 넓힌다.</li><li>모서리의 거스러미를 없애고, 붙일 면을 사포 220 과 알코올로 손질한다. 알루미늄과 카본이 직접 닿지 않게 풀 층 (0.15) 을 남긴다: 낚싯줄 0.15 토막을 끼운다.</li></ol>'+H_, encoding='utf8')
    json.dump(dict(made=__import__('datetime').datetime.now().isoformat(timespec='seconds'), feet=G_, total_g=round(2*sum(g['g'] for g in G_.values()), 1)), open(O_/'L발.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1); print(json.dumps(G_, ensure_ascii=False))
