"""몸통 1-2 이음 (페이지 x 114) 강도 손 계산: 배터리 윗뚜껑으로 윗면이 뚫린 뒤. python tools/joint12_strength.py [결과 json]
하중 = 이음 앞쪽에 있는 모든 것 (cg_2m items, 배터리 전체 = 끈 다리가 조각 1 바닥에 있으므로 모두 앞쪽) x g. 코 공기힘이 덜어 주는 몫은 0. 뚜껑은 힘을 안 받는다고 봄 (자석).
단면 = make_v3 도형을 x 마다 잘라 벽 1줄 (0.5 mm) 만 셈 (채움 5 % = 0, tail_socket 과 같은 방법). 열린 구간의 비틀림 = 옆벽 2장이 위아래 반대로 휨 (vtail_strength.open_box 와 같은 방법).
접착: 실제 (맞댄 면 + 고리 같이) 와, 한 길만 남은 나쁜 쪽 = 맞댄 면 (조각 끝 면, 첫 층이라 속이 참) 만 / 이음 고리만 (겹침, 나머지 길이 0). 겹침 끝 집중 2배, 덜 붙은 곳 50 % 를 곱함.
강도 (가정, 시험편 아님): 에폭시-PLA 전단 5, 당김 5 MPa / PLA 층 사이 20 MPa / 뚫린 자리 모서리 집중 3배. 하드 랜딩 8 g = 내려오는 속도 2 m/s, 멈추는 거리 약 30 mm (가정)."""
import sys, json, math, re, pathlib, datetime, numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M, v3_params, tail_socket as TS
from shapely.ops import unary_union
ROOT = pathlib.Path(__file__).resolve().parent.parent; XJ = M.BCUT[1]; BOND, PLA, KT, KB, VOID = 5., 20., 3., 2., .5
FRONT = r'^(출력 몸통 1 |출력 코 모터|출력 배터리|배터리|앞 모터|앞 프롭|스피너|앞 ESC|STM32|분배판|BEC|수신기|전선: 배터리)'
def main():
    p = v3_params.read(); N = -p['plugDX']; FP, COL, plug, _ = M.fuselage(p, M.SRC); it = [q for q in json.loads((ROOT/'results_2m/cg_2m.json').read_text(encoding='utf8'))['items'] if re.search(FRONT, q['n'])]
    m = sum(q['m'] for q in it)/1e3; xc = sum(q['m']*q['x'] for q in it)/sum(q['m'] for q in it)-N; g = 9.80665; T_mot = .8      # 앞 모터 돌림힘 N m (45 N, 10x7 전 스로틀, 추정)
    zc = 40.; zs = -30.      # 앞쪽 무게 높이 / U 단면 비틀림 중심 (바닥 아래, 추정)
    C = {'당김 3.8 g + 앞 모터': dict(nz=3.8, ny=.0, Tm=T_mot, F=45.), '하드 랜딩 8 g + 옆 2 g': dict(nz=8., ny=2., Tm=0., F=0.), '호버 100 % (2.8 g) + 옆 0.5 g': dict(nz=2.8, ny=.5, Tm=0., F=0.), '거꾸로 -2 g + 옆 1 g': dict(nz=-2., ny=1., Tm=0., F=0.)}
    xs = [20, 50, 70, 90, 104, 113.5, 114.5, 124, 140, 155, 163]; S = {x: TS.sec(FP[0] if x < XJ else FP[1], x) for x in xs}; ring = TS.sec(COL[0], 113); Lo = 8.0; both = S[113.5].union(ring)
    strip = lambda G, w: unary_union([P.difference(P.buffer(-w)) for P in getattr(G, 'geoms', [G]) if P.area > 2])
    L0, L1 = M.LID['cf'], M.LID['cb']; mid = (L0+L1)/2; out = {}
    def nbar(G, My, Mz, Tn, x, F):      # 단면 G 의 가장 큰 당김+비틀림 응력
        A, cy, cz, *_ = TS.prop(G); b = G.bounds; h, w = b[3]-b[1], b[2]-b[0]; s = TS.stress(G, My, Mz, G)+F/A
        t = A/(2*h+w); Vw = Tn*1e3/w; return s+6*Vw*abs(x-mid)/(t*h*h), A
    for k, c in C.items():
        q = {}; Tn = c['Tm']+m*g*c['ny']*(zc-zs)/1e3; arm = lambda x: x-xc; My = lambda x: m*g*c['nz']*arm(x); Mz = lambda x: m*g*c['ny']*arm(x); V = math.hypot(m*g*c['nz'], m*g*c['ny'])+Tn*1e3/99
        r = {}
        for x, G in S.items(): s, A = nbar(strip(G, .5), abs(My(x)), abs(Mz(x)), Tn, x, c['F']); tau = 2*V/A; r[x] = [round(s, 2), round(tau, 2), round(math.hypot(s, 2*tau), 2)]      # 전단 = 평균의 2배
        q['PLA 단면 [x: 당김, 전단, 합 MPa]'] = r; w = max(v[2] for v in r.values()); q['PLA 안전율 (모서리 집중 3배)'] = round(PLA/(w*KT), 1); q['PLA 안전율 (집중 없이)'] = round(PLA/w, 1)
        s, A = nbar(S[113.5], abs(My(XJ)), abs(Mz(XJ)), Tn, XJ, c['F']); e = math.hypot(s, 2*V/A); q['맞댄 면만 MPa'] = round(e, 2); q['맞댄 면 안전율 (50 % 붙음, 집중 2배)'] = round(BOND*VOID/(e*KB), 1); q['맞댄 넓이 mm2'] = round(A)
        s, A = nbar(both, abs(My(XJ)), abs(Mz(XJ)), Tn, XJ, c['F']); e = math.hypot(s, 2*V/A); q['맞댄 면 + 고리 MPa'] = round(e, 2); q['맞댄 면 + 고리 안전율 (50 % 붙음, 집중 2배)'] = round(BOND*VOID/(e*KB), 1)
        t_ = 2.0; s, A = nbar(ring, abs(My(XJ)), abs(Mz(XJ)), Tn, XJ, c['F']); n_ = math.hypot(s, 2*V/A)*t_; tau = n_/Lo; q['고리 PLA MPa'] = round(n_/t_, 2); q['고리 PLA 안전율 (집중 3배)'] = round(PLA/(n_/t_*KT), 1); q['고리 접착 전단 MPa'] = round(tau, 2); q['고리 접착 안전율 (50 % 붙음, 집중 2배)'] = round(BOND*VOID/(tau*KB), 1)
        q.update({'굽힘 Nm': round(abs(My(XJ))/1e3, 2), '옆 굽힘 Nm': round(abs(Mz(XJ))/1e3, 2), '비틀림 Nm': round(Tn, 2), '전단 N': round(V, 1)}); out[k] = q; print(k, json.dumps(q, ensure_ascii=False))
    mn = lambda s: min(v[x] for v in out.values() for x in v if x.startswith(s)); R = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), 가정=__doc__, 앞쪽무게kg=round(m, 3), 앞쪽무게중심_이음앞mm=round(XJ-xc, 1), 고리넓이mm2=round(ring.area), 경우=out,
        최소안전율={'접착 (실제: 맞댄 면 + 고리)': mn('맞댄 면 + 고리 안전율'), '접착 맞댄 면만': mn('맞댄 면 안전율'), '접착 고리만': mn('고리 접착 안전율'), 'PLA 몸통': mn('PLA 안전율 (모서리'), 'PLA 고리': mn('고리 PLA 안전율')}, 기준={'접착': 2.0, 'PLA': 1.5}); print(R['앞쪽무게kg'], R['앞쪽무게중심_이음앞mm'], R['최소안전율'])
    if len(sys.argv) > 1: pathlib.Path(sys.argv[1]).write_text(json.dumps(R, ensure_ascii=False, indent=1), encoding='utf8')
if __name__ == '__main__': main()
