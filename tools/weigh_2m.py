"""3mf 순무게 (gcode_net) + 비행기 자리 x -> 무게중심 셈에 쓸 json. python tools/weigh_2m.py <3mf 폴더> <결과 json>
x = 바뀐 출력물의 겉면 무게중심 (얇은 벽 출력이라 부피보다 겉면이 가까움, 추정)."""
import sys, json, pathlib, numpy as np, trimesh
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_v3 as M, gcode_net as G, v3_params
def main():
    d = pathlib.Path(sys.argv[1]); p = v3_params.read(); D = M.design(p); W = {}; H = {}
    for f in sorted(d.glob('*.3mf')):
        if '.in.' in f.name: continue
        for q in G.run(f):
            for n, v in q['parts'].items(): W[n] = W.get(n, 0)+float(v['g'])
    s = lambda k: sum(v for n, v in W.items() if n.startswith(k)); cx = lambda t: float((t.triangles_center[:, 0]*t.area_faces).sum()/t.area)-v3n
    v3n = p['plugDX']; ref = M.man(trimesh.load(next(M.OUT.glob('02_날개_오른쪽*참고용*')))); ys = [0]+[c or D['pocketY'][1] for c in M.CUTS]+[2000]; out = {}
    for i in range(5): out[f'날개 {i+1} ×2'] = (s(f'02_날개조각_오른쪽_{i+1}')+s(f'02_날개조각_왼쪽_{i+1}'), cx(M.tm(ref ^ M.box(0, 600, ys[i], ys[i+1], -50, 200))))
    t = lambda g, src=M.OUT: trimesh.load(next(src.glob(g))); out['에일러론 ×2'] = (s('03_'), cx(M.tm(M.add(*M.aileron(M.SRC)))))
    import surf as SF; out['에일러론 서보 뚜껑 ×2'] = (s('43_'), cx(M.tm(SF.wing_bay()[1])))
    import vtail as VTL; VP = VTL.parts(); vx = lambda *ks: cx(M.tm(M.add(*[v for n, v in VP.items() if any(n.startswith(k) for k in ks)])))      # 12-23 V 꼬리 (비행기 자리 메시)
    out['V 꼬리 가운데 블록'] = (s('11_'), vx('V 꼬리 가운데')); out['V 꼬리 고정판 ×2'] = (s('12_'), vx('V 판')); out['러더베이터 ×2'] = (s('13_'), vx('러더베이터')); out['V 꼬리 서보 뚜껑 ×2'] = (s('44_'), cx(M.tm(SF.tail_bay()[1])))
    out['몸통 3'], out['몸통 4 (꼬리 쪽)'] = (s('01_몸통조각_3of4'), 442.), (s('01_몸통조각_4of4'), 600.)      # 12-20 벽 2줄, 12-23 V 꼬리 비틀림 때문에 3줄. x 는 CG 표 값
    assert all(v[0] > 0 for v in out.values()), out; out = {k: [round(a, 1), round(b, 1)] for k, (a, b) in out.items()}
    json.dump(dict(parts=out, raw=W), open(sys.argv[2], 'w', encoding='utf8'), ensure_ascii=False, indent=1); print(json.dumps(out, ensure_ascii=False, indent=1))
if __name__ == '__main__': main()
