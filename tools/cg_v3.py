"""무게·무게중심 다시 셈 (CG_075_V3_REPORT 방식). python tools/cg_v3.py [3mf 순무게 바뀐 값 json] [결과 json]
기준 = CG_075_V3_REPORT.md 5 절 부품표 (지금 v3 배치, 4462 g / 294.5 mm). 좌표 = 진짜 코끝 0, 뒤로 + (페이지 x + 63.75).
1) 표를 그대로 다시 세어 4462 / 294.5 가 나오는지 봄 -> 2) 배치 ①~⑤ -> 3) 12-19 여유안 (MN501-S, 18", 6S, 붐 870, 출력물 새 순무게)."""
import sys, re, json, pathlib, copy
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parent.parent; NOSE = 63.75
def table():
    s = (ROOT/'CG_075_V3_REPORT.md').read_text(encoding='utf8'); s = s[s.index('## 5.'):s.index('## 6.')]
    it = []
    for L in s.splitlines():
        c = [q.strip() for q in L.strip().strip('|').split('|')]
        if len(c) == 4 and re.fullmatch(r'-?[\d.]+', c[1]) and re.fullmatch(r'-?[\d.]+', c[2]): it.append(dict(n=c[0], m=float(c[1]), x=float(c[2]), src=c[3]))
    return it
def tot(it): M = sum(q['m'] for q in it); return M, sum(q['m']*q['x'] for q in it)/M
def find(it, pat): r = [q for q in it if re.search(pat, q['n'])]; assert r, pat; return r
NP, MAC = 299.6, 204.0; AFT = NP-0.08*MAC; TGT = (261, 272)
T18 = [(917, 3.9), (1450, 7.1), (2003, 11.3), (3276, 22.4), (4644, 38.4)]      # P18x6.1 (g, A @ 약 24 V), T-Motor 표
def hover(M, x, xf, xr, V=22.2, Vt=24.0, cap=5.2*0.8, esc=0.95):
    fF = (xr-x)/(xr-xf); T = [fF*M/2, (1-fF)*M/2]; g, a = zip(*T18); P = [np.interp(t, g, np.array(a)*Vt) for t in T]
    I = [p/V for p in P]; It = 2*sum(I)/esc; return dict(앞모터g=round(T[0]), 뒤모터g=round(T[1]), 모터A=[round(i, 1) for i in I], 전체A=round(It, 1), 분=round(cap/It*60, 1), 가장힘든몫=round(max(T)/4644*100, 1))
def mc(it, n=20000, seed=1):
    r = np.random.default_rng(seed); m = np.array([q['m'] for q in it]); x = np.array([q['x'] for q in it])
    pr = np.array([q['n'].startswith('출력') for q in it]); es = np.array(['추정' in q['src'] for q in it])
    Ms, Xs = [], []
    for _ in range(n):
        mm = m*np.where(pr, r.normal(1.03, 0.04, len(m)), 1.0); xx = x+np.where(es, r.normal(0, 20, len(m)), 0.0); M = mm.sum(); Ms.append(M); Xs.append((mm*xx).sum()/M)
    return [round(float(v), 1) for v in np.percentile(Xs, [5, 50, 95])], [round(float(v)) for v in np.percentile(Ms, [5, 50, 95])]
def report(name, it, xf, xr):
    M, x = tot(it); h = hover(M, x, xf, xr); xs, ms = mc(it)
    d = dict(무게g=round(M, 1), CG=round(x, 1), CG_5_50_95=xs, 무게_5_50_95=ms, 정적여유pct=round((NP-x)/MAC*100, 1), TW100=round(4*4644/M, 2), TW80=round(4*3276/M, 2), 호버=h)
    print(name, json.dumps(d, ensure_ascii=False)); return d
def main():
    it = table(); M, x = tot(it); print('표 다시 셈', round(M, 1), round(x, 2), '(보고서 4462 / 294.5)'); assert abs(M-4462) < 2 and abs(x-294.5) < 0.2
    # ---- ①~⑤ (CG_075_V3_REPORT 3 절)
    a = copy.deepcopy(it)
    for q in find(a, '^배터리'): q['x'] = 135
    for q in find(a, '^폰'): q['x'] = 288
    for q in find(a, '^(STM32|분배판|BEC|수신기)'): q['x'] = 170
    for q in find(a, '^GPS'): q['x'] = 300
    for q in find(a, r'리프트 ESC.*\(뒤'): q['x'] = 350
    a.append(dict(n='전선: 뒤 ESC 를 앞으로 옮긴 모터선 연장', m=10, x=(350+600)/2, src='추정'))
    M5, x5 = tot(a); print('①~⑤', round(M5, 1), round(x5, 2), '(보고서 4.47 kg / 283.1)')
    out = dict(base=report('지금 v3 (4S·MN3510)', it, -67, 600), b15=report('①~⑤ (4S·MN3510)', a, -67, 600))
    # ---- 12-19 여유안
    P = json.load(open(sys.argv[1], encoding='utf8')) if len(sys.argv) > 1 else {}
    xf, xr = -194.775+NOSE, 600.225+NOSE        # 페이지 liftX (boomY 47, liftA 53)
    out['new_no15'] = report('12-19 여유안, ①~⑤ 안 함 (뒤 ESC 모터 50 mm 앞)', newparts(copy.deepcopy(it), P, xf, xr, xr-50), xf, xr)
    b = newparts(copy.deepcopy(a), P, xf, xr, 350)
    out['new'] = report('12-19 여유안 (6S·MN501-S·18")', b, xf, xr)
    out['new_items'] = b
    if len(sys.argv) > 2: json.dump(out, open(sys.argv[2], 'w', encoding='utf8'), ensure_ascii=False, indent=1)
def newparts(b, P, xf, xr, xre):
    for q in find(b, r'리프트 모터 MN3510.*\(앞'): q.update(n='리프트 모터 MN501-S KV360 ×2 (앞)', m=350, x=xf, src='제조사 표 175 g (선 포함)')
    for q in find(b, r'리프트 모터 MN3510.*\(뒤'): q.update(n='리프트 모터 MN501-S KV360 ×2 (뒤)', m=350, x=xr, src='제조사 표 175 g (선 포함)')
    for q in find(b, r'리프트 프롭.*\(앞'): q.update(n='리프트 프롭 P18×6.1 ×2 (앞)', m=60, x=xf, src='추정 30 g (판매처 13~33 g)')
    for q in find(b, r'리프트 프롭.*\(뒤'): q.update(n='리프트 프롭 P18×6.1 ×2 (뒤)', m=60, x=xr, src='추정 30 g (판매처 13~33 g)')
    for q in find(b, r'모터 받침.*\(앞'): q['x'] = xf
    for q in find(b, r'모터 받침.*\(뒤'): q['x'] = xr
    for q in find(b, r'리프트 ESC.*\(앞'): q.update(n='리프트 ESC 6S 40 A ×2 (앞, 모터 50 mm 뒤)', m=52, x=xf+50, src='추정 (Air 40A 급 26 g)')
    for q in find(b, r'리프트 ESC.*\(뒤'): q.update(n=f'리프트 ESC 6S 40 A ×2 (뒤, x {xre:.0f})', m=52, x=xre, src='추정 (Air 40A 급 26 g)')
    for q in [q for q in b if '모터선 연장' in q['n']]: q.update(m=10*(xr-350)/(600-350), x=(350+xr)/2)
    for q in find(b, '^배터리'): q.update(n='배터리 6S 5200', m=755, src='추정 755 g (살 것, 크기 미확인)')
    for q in find(b, '^앞 모터'): q.update(n='앞 모터 AT3520 Long Shaft KV550 (6S)', m=218, src='제조사 표 218 g')
    for q in find(b, '^앞 ESC'): q.update(n='앞 ESC 6S 40~50 A (카울 안)')
    L0, L1 = 742.5, 870.0; tube = lambda D, d, L: np.pi/4*(D*D-d*d)*L/1000*1.55
    for q in find(b, '^붐 카본관'): q.update(n=f'붐 카본관 Ø25/23 × {L1:.0f} mm ×2', m=round(2*tube(25, 23, L1), 1), x=(-224.775+645.225)/2+NOSE)
    for q in find(b, '^날개 안쪽 스파'): q.update(n='날개 안쪽 스파 Ø20/18 × 810 mm', m=round(tube(20, 18, 810), 1))
    Lo = 666.9375-408.75
    for q in find(b, '^날개 바깥 스파'): q.update(n=f'날개 바깥 스파 Ø12/10 × {Lo:.0f} mm ×2', m=round(2*tube(12, 10, Lo), 1))
    # 전선: 26 g/m, 4가닥 (좌우 x 2) . 날개 속은 붐 따라 +30 mm, 붐 속은 모터 따라
    xw = 286.0
    for q in find(b, '날개 속 전원선'): q['m'] = round(q['m']+4*30*0.026, 1)
    for q in find(b, '붐 속 전원선 → 앞'): d_ = (-17)-(xf+50); q.update(m=round(q['m']+4*d_*0.026, 1), x=round(q['x']-d_/2, 1))     # 앞 ESC 가 -17 -> xf+50 으로 간 만큼 4가닥 연장
    for k, v in P.items():      # 3mf 순무게 차이 (같은 G-code 자로 잰 전/후 차이를 보고서 값에 더함), x 차이 (STL 무게중심 차이)
        for q in find(b, '^출력 '+re.escape(k)): q['m'] = round(q['m']+v['dg'], 1); q['x'] = round(q['x']+v.get('dx', 0), 1)
    return b
if __name__ == '__main__': main()
