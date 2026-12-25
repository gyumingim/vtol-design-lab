"""날개 이음 당김 시편 2판: (가) 에폭시만 3쌍, (사) 에폭시 + 눕혀 뽑은 PLA 띠 3쌍, 통짜 3개. python tools/joint_coupon2.py [출력 폴더] (프린터로 보내지 않음).
1판 (joint_coupon.py, 유리섬유 띠용) 과 다른 점: 두 짝 모두 맞댈 면이 판 바닥 (실제 1-2 이음과 같음), 기둥 모서리 R 0.5 (납작한 띠 네 장을 붙이려고), 통짜의 가운데 기둥 30 mm.
띠 = 0.2 mm 3겹 계단, 이음을 가로지르는 폭 30 / 22 / 14 (판 바닥 쪽이 넓고 그 면을 붙임). 첫째·셋째 겹의 줄이 이음을 가로지름."""
import sys, os, pathlib, math, re, zipfile; sys.path.insert(0, str(pathlib.Path(__file__).parent)); import joint_coupon as J, make_v3 as M, make_3mf as K, numpy as np, manifold3d as m3
J.R = .5; A, B, LP, ZT = J.A, J.B, J.LP, J.ZT; ST = (30., 22., 14.); WS = (11., 9.)
def hand(): return J.post() ^ M.box(-50, 50, -50, 50, LP-.01, 100)
def whole(): h = hand().translate([0, 0, -15]); return M.add(h, h.rotate([180, 0, 0]), J.rr(A, B, .5, -15.5, 15.5)).translate([0, 0, 15+ZT-LP])
def strip(w): return M.add(*[M.box(-w/2, w/2, -s/2, s/2, max(0, .2*i-.01), .2*(i+1)) for i, s in enumerate(ST)])
def parts(): return {'43_이음시편2_짝_맞댈면이바닥': J.post(), '43_이음시편2_통짜_이음없음': whole(), '43_이음시편2_맞춤대': J.jig(), '43_이음시편2_띠_폭11': strip(WS[0]), '43_이음시편2_띠_폭9': strip(WS[1])}
if __name__ == '__main__':
    d = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else 'results_2m/joint_coupon2').resolve(); d.mkdir(parents=True, exist_ok=True); w = pathlib.Path(os.environ.get('SC', d))/'coupon_w2'; w.mkdir(exist_ok=True)
    for n, m in parts().items(): M.tm(m).export(d/f'{n}.stl'); print(n, '부피', round(m.volume()), '크기', np.round(m.bounding_box(), 2).tolist(), '덩어리', len(m.decompose()))
    c = 1/math.sqrt(2); q = J.post().rotate([0, 0, 45]).rotate([90, 0, 0]).translate([(A-B)/2*c, J.JL/2, J.JZ+(A+B)/2*c]); print('맞춤대와 겹침', round((q ^ J.jig()).volume(), 2), '책상에서', round(q.bounding_box()[2], 2)); per = 2*(A+B)-(8-2*math.pi)*.5; print('둘레', round(per, 1), '합격 kg', round(2*4.4*per/9.81, 1), '띠가 덮는 둘레', 2*sum(WS))
    b = dict(brim_width='5'); S = K.w(4, 100); H = ZT-LP+2; T = dict(K.w(1, 100), brim_width='0', infill_direction='0')
    pl = [('이음 시편 2판: 짝 12 + 통짜 3 + 맞춤대 3 + 띠 16', [K.P('43_이음시편2_짝', b, [(LP-2, ZT, S)])]*12+[K.P('43_이음시편2_통짜', b, [(0, H, S), (30+2*(ZT-LP)-H, 30+2*(ZT-LP), S)])]*3+[K.P('43_이음시편2_맞춤대', dict(K.w(2, 10), brim_width='3'))]*3+[K.P('43_이음시편2_띠_폭11', T)]*8+[K.P('43_이음시편2_띠_폭9', T)]*8)]
    pr = K.project('PLA', w)[0]; K.build(d, w/'c.in.3mf', pl, pr); r = K.cli(['--slice', '0', '--arrange', '0', '--orient', '0', '--export-3mf', 'c.3mf', 'c.in.3mf'], w); print(r.returncode); (d/'이음시편2_PLA.3mf').write_bytes((w/'c.3mf').read_bytes())
    z = zipfile.ZipFile(w/'c.3mf'); s = z.read('Metadata/slice_info.config').decode(); print(re.findall(r'key="(prediction|weight|support_used)" value="([^"]*)"', s), re.findall('<warning[^>]*>', s)); (w/'p.png').write_bytes(z.read('Metadata/plate_1.png'))
    g = z.read('Metadata/plate_1.gcode').decode().splitlines(); ob, zz, x, y, L, BB = None, 0, 0, 0, {}, {}; ids = set(re.findall(r'object id="(\d+)"', s))      # 띠의 겹마다 줄 방향 (길이 합)
    for l in g:
        if l.startswith('; start printing object'): ob = int(l.rsplit(':', 1)[1])
        elif l.startswith('; Z_HEIGHT:'): zz = float(l.split(':')[1])
        elif l.startswith('G1') :
            v = {t[0]: float(t[1:]) for t in l.split(';')[0].split()[1:] if t[0] in 'XYE' and re.fullmatch(r'-?[\d.]+', t[1:])}; X, Y = v.get('X', x), v.get('Y', y)
            if v.get('E', 0) > 0 and zz < .7 and ob: q_ = BB.setdefault(ob, [1e9, -1e9, 1e9, -1e9]); q_[:] = [min(q_[0], X), max(q_[1], X), min(q_[2], Y), max(q_[3], Y)]; L.setdefault((ob, round(zz, 1)), {}); k = int(round(math.degrees(math.atan2(Y-y, X-x)) % 180/45)*45) % 180; L[ob, round(zz, 1)][k] = round(L[ob, round(zz, 1)].get(k, 0)+math.hypot(X-x, Y-y), 1)
            x, y = X, Y
    for k in sorted(L, key=str)[-6:]: print('  줄 방향 (물체, 높이)', k, L[k], '크기', [round(BB[k[0]][1]-BB[k[0]][0], 1), round(BB[k[0]][3]-BB[k[0]][2], 1)] if k[0] else '')
