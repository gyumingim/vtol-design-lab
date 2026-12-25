"""구조 해석용 도형 떠 두기: 지금 코드의 부품을 비행기 자리 그대로 저장 (다른 작업이 파일을 고쳐도 해석 중 안 바뀌게). python tools/fea_geom.py"""
import fea_core as C, numpy as np, pickle, subprocess, datetime, json
import make_v3 as M, v3_params, vtail as VT, nose_mount as NM, fold as FO
def arr(m): q = m.to_mesh(); return np.asarray(q.vert_properties)[:, :3].astype(float).copy(), np.asarray(q.tri_verts).astype(np.int32).copy()
if __name__ == '__main__':
    p = v3_params.read(); FP, COL, plug, _ = M.fuselage(p, M.SRC); D = M.design(p); O = {}; W = p['wall']; c1, c2, c3 = M.BCUT[1:4]; H = p['trZ']; ra, rb = M.RING12['a'], M.RING12['b']
    solid = lambda ins: M.loft(p, ins, -70, 640)      # 안쪽으로 ins 줄인 속
    # 이음 고리·입술의 0.15~0.3 mm 접착 틈을 살로 채워 하나로 이음 (접착 힘은 그 면에서 따로 잼)
    zone = M.box(c1-ra, c1+rb, -60, 60, -10, 120) + M.box(c2-9, c2+8, -60, 60, -10, 120)
    solids = M.add(*FP, *COL); near = M.add(*COL).bounding_box()
    gap1 = (M.loft(p, 2.95, c1-ra, c1+rb, (c1, 1))-M.loft(p, 3.2, c1-ra-1, c1+rb+1, (c1, 1))); gap2 = (M.loft(p, 2.95, c2-.05, c2+8)-M.loft(p, 3.2, c2-1, c2+9)); gap3 = M.loft(p, 2.95, c3-4, c3+8, (c3, -1))-M.loft(p, 3.2, c3-5, c3+9, (c3, -1))      # 12-25: 고리가 이음 입구 단면으로 곧게 됨 (make_v3.collar) -> 접착 틈도 같은 자리에서 채움
    # 채움은 고리가 있는 곳만: 고리를 안쪽으로 0.3 옮긴 그림자와 겹치는 곳
    def shadow(ring, g): return g ^ M.add(*[ring.translate([0, a, b]) for a, b in ((.25, 0), (-.25, 0), (0, .25), (0, -.25))])
    lip = FP[1] ^ M.box(c2, c2+9, -60, 60, -10, 120)
    fill = M.add(shadow(COL[0], gap1), shadow(lip, gap2), shadow(COL[1], gap3))
    if M.SCARF: fill += (M.scarf(p, -.05)-M.scarf(p, .2)-M.loft(p, 5.15, 0, 200, (c1, 1))) ^ M._pr(M.lid_shapes()[2].union(M.lid_shapes()[3]))      # 비스듬한 겹침의 접착 틈
    zt = (COL[1].bounding_box()[2]+COL[1].bounding_box()[5])/2; tube = M.cyl((453.75+.5, 0, 46.5), (700, 0, 46.5), 22.5)-M.cyl((400, 0, 46.5), (720, 0, 46.5), 20.0)      # 꼬리관 (접착)
    body = M.add(solids, fill); O['body'] = arr(M.add(body, tube)); O['body_notube'] = arr(body)
    slit = M.box(c1-.1, c1+.1, -70, 70, -20, 130) ^ (M.loft(p, -1, c1-20, c1+20)-M.loft(p, 2.95, c1-20, c1+20)); O['body_nobutt'] = arr(M.add(body, tube)-slit)      # 맞댄 면이 안 붙은 경우: 0.2 mm 틈
    for i, m in enumerate(FP): O[f'fp{i+1}'] = arr(m)
    for i, m in enumerate(COL): O[f'col{i+1}'] = arr(m)
    O['lid'] = arr(M.battery_lid(p, M.SRC)); O['hatch'] = arr(M.rear_lid(p, M.SRC)); O['hub'] = arr(D['block']); O['plug'] = arr(plug.translate([p['plugDX'], 0, 0]) if plug.bounding_box()[0] > -20 else plug); O['adapter'] = arr(NM.adapter(H)); O['nring'] = arr(NM.ring(H, p['plugDX'])); O['vblock'] = arr(VT.block())
    import legs2 as L2; lg, _ = L2.make(p, M.add(*FP), COL[0])
    for n, m in lg.items(): O['leg_'+n] = arr(m)
    for k_ in ('front', 'rear'):      # 다리 틀 한 덩어리 (가로대는 접착 틈 0.1 을 메워 붙음, 안은 빈 관)
        fr_ = L2.frame(k_); x_ = L2.LEG[k_]['bar']; L_ = L2.BAR['L']/2; O['frame_'+k_] = arr(M.add(fr_['saddle'], fr_['corner_1'], fr_['corner_-1'], M.cyl((x_, -L_, L2.BAR['z']), (x_, L_, L2.BAR['z']), L2.BAR['D']+L2.BAR['gap']+.1)-M.cyl((x_, -L_-1, L2.BAR['z']), (x_, L_+1, L2.BAR['z']), L2.BAR['d'])))
    O['body_pads'] = arr(M.add(body, tube, M.j23_rods(M.J23['D']+.1), *([M.rod_holes()] if M.RODS else []))); O['lip'] = arr(lip)      # 12-24 밤: 안쪽 받침 35 가 없어져 몸통 = 해석 모양. 부품 사이 빈틈을 메우는 칸이 없는지는 fea_body 가 잼
    for n, m in zip(('base', 'jaw', 'lever'), M.clamp()): O['cl_'+n] = arr(m)
    for n, m in VT.parts().items(): O['vt_'+n] = arr(m)
    for s, d in ((1, 'R'), (-1, 'L')):
        t = M.trimesh.load(next(M.OUT.glob('02_날개_오른쪽*' if s > 0 else '02_날개_왼쪽*'))); O['wing'+d] = (np.array(t.vertices), np.array(t.faces, np.int32))
        t = M.trimesh.load(next(M.SRC.glob('03_에일러론_오른쪽*' if s > 0 else '03_에일러론_왼쪽*'))); O['ail'+d] = (np.array(t.vertices), np.array(t.faces, np.int32))
    meta = dict(p=p, hub=D['hub'], BCUT=M.BCUT, plugDX=p['plugDX'], CP=M.CP, X_SOLID=M.X_SOLID, LID=M.LID, LIDSCR=M.lid_scr(p) if M.LS else [], LIDSOLID=M.LIDSOLID, HATCH=M.HATCH, NM=dict(PF=NM.PF, PB=NM.PB, F=NM.F, XPROP=NM.XPROP, AD=NM.AD, MOT=NM.MOT), VT=VT.VT, rodx=[VT.xR(1), VT.xR(-1)], XL=VT.XL, tubes=[FO.tubes(p, k) for k in (0, 1)], XH=FO.XH, LEG=L2.LEG, YB=L2.YB, MOUNT=L2.MOUNT, YS=L2.YS, HB=L2.HB, ZF=L2.ZF, PPbolt=L2.PP['bolt'], TOP=L2.TOP, SEAT=L2.SEAT, SUS=L2.SUS, BARD=L2.BAR, TILT=L2.TILT, UG=L2.UG, UT=L2.UT, TUBL=L2.TUB['L'], FY=L2.FY, LEGW=L2.WALL*2, LEGF=L2.INFILL, VPARTS={k: v for k, v in vars(VT).items() if k in ('CG_', 'SG_')}, fold=FO.J, T100=4.644*9.80665,
        items=json.loads((C.ROOT/'results_2m/cg_2m.json').read_text(encoding='utf8'))['items'], git=subprocess.run(['git', 'rev-parse', '--short', 'HEAD'], cwd=C.ROOT, capture_output=True, text=True).stdout.strip(), made=datetime.datetime.now().isoformat(timespec='seconds'))
    pickle.dump(dict(geo=O, meta=meta), open(C.WORK/'geom.pkl', 'wb'))
    for k, (v, f) in O.items(): print(k, len(f), np.round(v.min(0), 1), np.round(v.max(0), 1))
    import manifold3d as m3
    b = M.add(body, tube); print('body 조각 수', len(b.decompose()), [round(q.volume()) for q in b.decompose()][:8], '채움 부피', round(fill.volume()))
    print({k: v for k, v in meta.items() if k in ('hub', 'NM', 'tubes', 'XH', 'rodx', 'XL', 'git', 'CP')})
