"""12-23 배터리 윗뚜껑: 바뀐 출력물의 순무게·x 차이 + 새 부품 (같은 G-code 자로 전/후). python tools/lid_delta.py <전 3mf 폴더> <새 3mf 폴더> <전 STL 폴더> <새 STL 폴더> [결과 json]
무게 = gcode_net 순무게 (서포트·브림 뺌). x = 출력 STL 겉면 무게중심 (바뀐 것은 차이, 새 것은 비행기 자리 make_v3 도형에서). x 는 코끝 0 (페이지 x + 63.75)."""
import sys, json, pathlib, datetime, numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import gcode_net as G, nose_delta as ND, make_v3 as M, v3_params
PARTS = [q for q in ND.PARTS if q[0] != '출력 코 모터 받침 플러그']      # 몸통 1 (DN_X), 몸통 2 (UP_X), 이음고리 1-2 (UP_X)
NEW = [('출력 배터리 윗뚜껑', 'PLA_1_몸통', '29_배터리뚜껑'), ('출력 배터리 끈 다리 ×2', 'PLA_1_몸통', '30_배터리끈다리')]
if '--1224' in sys.argv: sys.argv.remove('--1224'); NEW = [('출력 배터리 뒤 멈춤 (받침 + 꽂는 판)', 'PLA_1_몸통', '31_배터리뒤멈춤')]      # 12-24 이음 보강 + 뒤 멈춤 (자석·뚜껑·끈 다리는 이미 앞 기록에 있음)
MAG_G = 4*np.pi/4*6**2*3*7.5e-3      # 네오디뮴 Ø6 x 3 원판 4개 (밀도 7.5, 계산)
def sx(m):      # 겉면 무게중심 x (비행기 자리)
    t = M.tm(m); return float((t.triangles_center[:, 0]*t.area_faces).sum()/t.area)
def main():
    a3, b3, aS, bS = sys.argv[1:5]; out = {}; p = v3_params.read(); N = -p['plugDX']
    for n, f, k, s, sg in PARTS:
        g0, g1 = ND.grams(a3, f, k), ND.grams(b3, f, k); out[n] = dict(g_전=round(g0, 1), g_새=round(g1, 1), dg=round(g1-g0, 1), dx=round(sg*(ND.cz(bS, s)-ND.cz(aS, s)), 1))
    if len(NEW) == 1:      # 12-24: 더한 벽은 띠 자리 (x 90~114 / 114~164) 에 몰려 있음 → 겉면 중심 대신 띠 가운데로 dx 를 냄
        FP = M.fuselage(p, M.SRC)[0]
        for n, m, xb in (('출력 몸통 1', FP[0], 104.), ('출력 몸통 2', FP[1], 137.)): v = out[n]; v['dx'] = round(v['dg']*(xb-sx(m))/v['g_새'], 1)
    geo = {'출력 배터리 윗뚜껑': [M.battery_lid(p)], '출력 배터리 끈 다리 ×2': M.strap_legs(p), '출력 배터리 뒤 멈춤 (받침 + 꽂는 판)': list(M.battery_stop(p))}
    new = {}
    for n, f, k in NEW:
        g = ND.grams(b3, f, k); xs = [sx(m) for m in geo[n]]; new[n] = dict(g=round(g, 1), x=round(float(np.mean(xs))+N, 1))
    if len(NEW) > 1: new['네오디뮴 자석 Ø6x3 ×4 (뚜껑 2 + 몸통 2)'] = dict(g=round(MAG_G, 1), x=round(M.LID['mag'][2]+N, 1))
    r = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), src=sys.argv[1:5], 바뀐것=out, 새것=new, 전장=dict(M.ELEC))
    print(json.dumps(r, ensure_ascii=False, indent=1))
    if len(sys.argv) > 5: pathlib.Path(sys.argv[5]).write_text(json.dumps(r, ensure_ascii=False, indent=1), encoding='utf8')
if __name__ == '__main__': main()
