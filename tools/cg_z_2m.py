"""12-21 무게중심 높이 (z) 셈. python tools/cg_z_2m.py [결과 json]
부품표 = results_2m/cg_2m.json 의 'items' (무게·x 는 그대로). 높이만 여기서 붙임.
z = STL 좌표 (몸통 바닥 0, 위 +, 실제 mm). 출력물은 비행기 자리 메시의 부피 무게중심, 구입품은 자리 (inside_v3·scene_v3 값), 전선·나사 등은 추정.
다리는 출력 자세가 선 자세라고 봄 (높이 125.7 = 바닥 -> 땅, 추정)."""
import sys, re, json, pathlib, datetime, numpy as np, trimesh
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import v3_params, make_v3 as M, make_boom_mounts as BM
ROOT = pathlib.Path(__file__).resolve().parent.parent
def cz(m):      # 부피 무게중심 z
    t = m if isinstance(m, trimesh.Trimesh) else M.tm(m); return float(t.center_mass[2])
def main():
    p = v3_params.read(); D = M.design(p); FP, COL, plug, seat = M.fuselage(p, M.SRC)
    it = json.loads((ROOT/'results_2m/cg_2m.json').read_text(encoding='utf8'))['items']
    O, S = M.OUT, M.SRC; L = lambda d, g: trimesh.load(next(d.glob(g)))
    BZ, SZ, TZ = p['boomZ'], p['sparZ'], p['trZ']; T = p['tail']
    import vtail as VTL; V = VTL.VT; TUBE = V['ZT']; VP = VTL.parts(); vz = lambda k: cz(M.add(*[v for n, v in VP.items() if n.startswith(k)]))      # 12-23 V 꼬리
    rz = lambda k: float(np.mean([np.mean([VTL.at(1, *q)[2] for q in v[:2]]) for n, v in VTL.rods_local(1).items() if n.startswith(k)]))
    sw = V['srv']; srvZ = VTL.at(1, VTL.XL+V['srvP'][1]*V['c']+sw[2]/2, 0, V['sJ']+V['srvP'][0]+sw[0]/2)[2]
    leg = lambda g: (lambda t: float(t.center_mass[2]-t.bounds[1][2]))(L(S, g))
    wing = L(O, '02_날개_오른쪽*참고용*'); ail = L(S, '03_*+Y*')
    esc_z = BZ+BM.FLOOR-BM.ESC[2]/2
    R = [  # (정규식, z, 근거)
        (r'^출력 몸통 1', cz(FP[0]), '메시'), (r'^출력 몸통 2', cz(FP[1]), '메시'), (r'^출력 몸통 3', cz(FP[2]), '메시'), (r'^출력 몸통 4', cz(FP[3]), '메시'),
        (r'^출력 몸통 이음고리 1-2', cz(COL[0]), '메시'), (r'^출력 몸통 이음고리 3-4', cz(COL[1]), '메시'), (r'^출력 코 모터 받침 플러그', cz(plug), '메시'),
        (r'^출력 뒤 뚜껑', cz(L(O, '10_*')), '메시'), (r'^출력 타공판', 4.4+3, '바닥 판 (추정)'), *[('^'+re.escape(n)+'$', z, 'legs2.items') for n, _, _, z in __import__('legs2').items()], (r'^출력 다리 안쪽', 9.0, 'legs2 메시'),
        (r'^출력 다리 레일', 5.0, '바닥 (추정)'), (r'^출력 날개 클램프', float(np.mean([cz(m) for m in M.clamp()])), '메시'), (r'^출력 스파 부싱|^날개 안쪽 스파|^꺾임 이음|^날개 바깥 스파|^조각 맞춤 봉', SZ, '스파 축'),
        (r'^클램프 핀', p['pinZ'], '핀 축'), (r'^날개 커넥터|^뿌리 커넥터|^커넥터 꽂이', 72.0, '날개 뿌리 (추정)'),
        (r'^뒤 뚜껑 접시머리', 80.0, '뚜껑 둘레 (추정)'), (r'^배터리 6S', M.TRIM['H']/2+M.BAT['z0'], '칸 가운데 (추정, 팩 높이 미정)'),
        (r'^리프트 모터 MN501', BZ+12.5+33.9/2, '붐 위'), (r'^리프트 프롭', BZ+17.5+33.9, '붐 위'), (r'^리프트 모터 받침', BZ+4, '붐 클램프 (추정)'), (r'^리프트 ESC', esc_z, '허브 밑'),
        (r'^앞 모터|^앞 프롭|^스피너|^출력 모터 어댑터|^출력 코 연장|^모터 나사', TZ, '추력축'), (r'^앞 ESC', M.FESC['z0']+M.FESC['H']/2, '왼쪽 옆벽 (추정)'),
        (r'^붐 카본관|^출력 붐|^접이 관절|^붐 앞 끝 무게추|^전선: 붐 속|^모터선 연장|^전선: 뒤 ESC', BZ, '붐 축'),
        (r'^힌지 봉', rz('러더베이터 힌지'), 'V 판 힌지 봉 가운데'), (r'^꼬리 서보 KST', srvZ, 'V 판 서보 주머니'),
        (r'^V 판 카본관', rz('V 판 카본관'), '관 가운데'), (r'^V 판 맞춤', rz('V 판 맞춤'), '봉 가운데'), (r'^V 판 접시|^V 꼬리 서보 플러그', TUBE+8, '블록 (추정)'), (r'^꼬리 서보 선', TUBE, '꼬리관 속'), (r'^꼬리관', TUBE, '꼬리관 축'),
        (r'^에일러론 서보', 64.4+6.5, '서보 주머니'), (r'^GPS', 41+7.5, '받침판 위'), (r'^폰 Galaxy', 17.63+3.8, '보스 위'), (r'^폰 받침', 15.0, '추정'),
        (r'^전장: (Pixhawk|비행|진동)|^출력 비행 제어기', 44.0, '받침판 위'), (r'^전장: 거리', 62.0, '날개 밑 (추정)'), (r'^출력 거리', 68.0, '날개 밑'), (r'^전장: 콘덴서 470', 66.0, '허브 옆 (추정)'), (r'^전장|^출력 전장판', 42.0, '오른쪽 옆벽'), (r'^출력 폰 받침', 14.0, '바닥'), (r'^출력 꼬리', TUBE, '꼬리관 축'),
        (r'^출력 배터리 윗뚜껑', cz(M.battery_lid(p)), '메시'), (r'^출력 배터리 뒤 멈춤', float(np.mean([cz(m) for m in M.battery_stop(p)])), '메시'), (r'^출력 배터리 끈 다리', float(np.mean([cz(m) for m in M.strap_legs(p)])), '메시'),
        (r'^네오디뮴', M.lid_mag(p)[0][2], '뚜껑 뒤 끝 (자석 자리)'), (r'^배터리 벨크로', M.BAT['z0']+M.BAT['H']/2, '배터리 둘레 (추정)'),
        (r'^전선: 전원선 분배판|^전선: 날개 속|^XT60', 70.0, '날개 뿌리 쪽 (추정)'), (r'^전선: 배터리 (XT90|AS150U)', 88.0, '뚜껑 위 (추정)'), (r'^전선: 배터리|^전선: 분배판 → 앞', 60.0, '추정'), (r'^전선: 신호선', 55.0, '추정'),
        (r'^M3 나사|^에폭시', 45.0, '몸통 가운데 (추정)'), (r'^피토', 72.0, '날개 (추정)'),
        (r'^출력 날개 [1-5]', cz(wing), '날개 메시'), (r'^출력 에일러론', cz(ail), '메시'),
        (r'^출력 V 꼬리 가운데', vz('V 꼬리 가운데'), '메시'), (r'^출력 V 꼬리 고정판', vz('V 판'), '메시'), (r'^출력 러더베이터', vz('러더베이터'), '메시'), (r'^출력 V 꼬리 서보 뚜껑', srvZ, 'V 판 서보 자리')]
    rows = []
    for q in it:
        h = [r for r in R if re.search(r[0], q['n'])]; assert h, q['n']; rows.append(dict(n=q['n'], m=q['m'], x=q['x'], z=round(float(h[0][1]), 1), how=h[0][2]))
    m = np.array([r['m'] for r in rows]); z = np.array([r['z'] for r in rows]); Z = float((m*z).sum()/m.sum())
    est = np.array(['추정' in r['how'] or '가정' in r['how'] for r in rows]); rng = np.random.default_rng(1); s = []
    for _ in range(20000): zz = z+np.where(est, rng.normal(0, 10, len(z)), 0); s.append((m*zz).sum()/m.sum())
    out = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), src='results_2m/cg_2m.json items + v3_params + 출력/원본 STL', trZ_mm=TZ,
               무게g=round(float(m.sum()), 1), CGz_mm=round(Z, 1), CGz_5_50_95=[round(float(v), 1) for v in np.percentile(s, [5, 50, 95])], 축_무게중심_차_mm=round(TZ-Z, 1), 꼬리관z_mm=round(TUBE, 1), rows=rows)
    if len(sys.argv) > 1: pathlib.Path(sys.argv[1]).write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding='utf8')
    for r in sorted(rows, key=lambda r: -r['m']*abs(r['z']-Z))[:15]: print(f"{r['m']:7.1f} g  z {r['z']:6.1f}  {r['n']}  ({r['how']})")
    print('무게', out['무게g'], '무게중심 z', out['CGz_mm'], '(5/50/95 %', out['CGz_5_50_95'], ') 추력축', TZ, '차', out['축_무게중심_차_mm'], '꼬리관', out['꼬리관z_mm'])
if __name__ == '__main__': main()
