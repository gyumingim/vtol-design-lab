"""12-21 앞 트랙터 프롭 (APC 10x7E, Ø254) 원판과 주변 사이 틈. python tools/prop_clear.py [축 높이 mm ...]
원판 = 프롭 면 (12-24 실물 모터 길이: 입술 앞 31 mm, nose_mount.XPROP) 에서 앞뒤 ±10 mm 두께의 원통 (날 휨·흔들림 여유, 가정). 상대 = 날개 STL (출력), 붐 관, 리프트 모터·클램프 상자, 리프트 프롭 원판 (18", 두께 12), 앞 무게추 자리.
땅 = 페이지 다리 땅 (z -125.75, 다리 그대로). 축 높이를 여러 개 주면 각각 셈 (기본 = 지금 페이지 trZ, 옛 56.25)."""
import sys, pathlib, json, numpy as np, trimesh
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import v3_params, make_v3 as M, fold as FO
p = v3_params.read(); import nose_mount as NM; X0 = NM.XPROP; R = 254/2; ZG = -16.766666666666666*7.5
wing = M.man(trimesh.load(next(M.OUT.glob('02_날개_오른쪽*참고용*')))); wing = M.add(wing, M.mir(wing))
Y, BZ = p['boomY'], p['boomZ']; oth = {}
for s in (1, -1):
    oth.setdefault('붐 관', []).append(M.cyl((p['boomX0'], s*Y, BZ), (p['boomX1'], s*Y, BZ), 25))
    for k in (0, 1): oth.setdefault('리프트 모터·클램프', []).append(FO.motor(p, k).translate([0, 0, 0]) if s > 0 else M.mir(FO.motor(p, k)))
    for k, lx in enumerate(p['liftX']): oth.setdefault('리프트 프롭 원판 18"', []).append(M.cyl((lx, s*Y, BZ+17.5+33.9-6), (lx, s*Y, BZ+17.5+33.9+6), 457.2))
oth = {k: M.add(*v) for k, v in oth.items()}; oth['날개'] = wing
def run(z):
    d = M.cyl((X0-10, 0, z), (X0+10, 0, z), 2*R); r = {k: round(float(d.min_gap(m, 400)), 1) for k, m in oth.items()}
    r['땅 (다리 그대로)'] = round(z-R-ZG, 1); r['겹침 mm3'] = round(sum((d ^ m).volume() for m in oth.values()), 3); return r
if __name__ == '__main__':
    zs = [float(a) for a in sys.argv[1:]] or [56.25, p['trZ']]
    out = {f'축 z {z:g}': run(z) for z in zs}; print(json.dumps(out, ensure_ascii=False, indent=1))
