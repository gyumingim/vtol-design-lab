"""시험3: C3 바깥 조각 (C3O_R) 의 바깥 스파 구멍 둘레만 잘라 낸 시편 3개. 높이 20 전부, 놓는 방향·보강·설정은 C3 판 그대로. 지붕 꼴 뾰족한 쪽 = 위, 앞쪽 옆면의 홈 수 = 번호.
층 시간이 짧으면 식는 정도가 C3 판과 달라지므로 천천히 찍는 빈 기둥 하나를 같이 둠. python make_mouth.py [기둥 빠르기 mm/s] -> stl/MOUTH_1~3.stl, 3mf/시험3_날개구멍입구.3mf, out/mouth.json (slice_all.py 와 같은 길, 프린터로 안 보냄)"""
import sys, json, re, pickle, zipfile, datetime, hashlib, numpy as np, trimesh, manifold3d as m3; import slice_all as S; from slice_all import mm, HERE, WK
NM = '시험3_날개구멍입구'; V = sys.argv[1] if len(sys.argv) > 1 else '6'; pk = pickle.load(open(HERE/'out/C3O_R.pkl', 'rb')); R, off = np.array(pk['R'], float), np.array(pk['off'], float); t = trimesh.load(HERE/'stl/C3O_R.stl'); A = mm(t.vertices, t.faces)
P = lambda q: np.asarray(q, float)@R.T+off; osp = lambda y: np.array([230+52*(y-301)/603, y, 74-1.7*(y-301)/603]); c = osp(401.); W = 13.
def prism(xz, y0, y1):      # 기체 x, z 꼴을 y 로 뽑음 -> 판 좌표
    return m3.Manifold.hull_points(np.array([P((c[0]+a, y, c[2]+b)) for a, b in xz for y in (y0, y1)], np.float32))
body = prism([(-W, -W), (W, -W), (W, W), (-W, W), (0, W+6)], 380, 420); D = dict(mods={}); T = []
for k in (1, 2, 3):
    cut = m3.Manifold()
    for j in range(k): z = (j-(k-1)/2)*5; cut += prism([(-W-1, z-.8), (-W-1, z+.8), (-W+1.2, z)], 380, 420)
    q = (A^body)-cut; n = f'MOUTH_{k}'; pcs = [p for p in q.decompose() if p.volume() > 1]; assert len(pcs) == 1, len(pcs); g = q.to_mesh(); v = g.vert_properties[:, :3]; b0, b1 = v.min(0), v.max(0); s = np.r_[(b0+b1)[:2]/2, 0]; o = trimesh.Trimesh(v-s, g.tri_verts); assert o.is_watertight; o.export(HERE/f'stl/{n}.stl')
    D['mods'][n] = [(a, np.asarray(vv, float)-s, f, m) for a, vv, f, m in pk['mods'] if not (mm(vv, f)^q).is_empty()]; T.append((n, dict(S.PLATES['C3_허브바깥_오른'][0][1]))); pickle.dump(dict(pk, name=n, off=off-s), open(HERE/f'out/{n}.pkl', 'wb')); print(n, o.extents.round(1), '부피', round(q.volume()/1e3, 2), 'cm3', [m[0] for m in D['mods'][n]])
tw = trimesh.creation.box((24, 24, 20)); tw.apply_translation((0, 0, 10)); tw.export(HERE/'stl/MOUTH_tower.stl'); T.append(('MOUTH_tower', dict(wall_loops='1', sparse_infill_density='0%', top_shell_layers='0', bottom_shell_layers='1', brim_width='3', outer_wall_speed=f'{V},{V}', inner_wall_speed=f'{V},{V}')))
POS = {0: (111., 140., 1), 1: (52., 200., 1), 2: (200., 62., 1), 3: (150., 105., 0)}; S.pack = lambda q: POS      # 1번은 C3 판에서 구멍이 있는 자리
WK.mkdir(parents=True, exist_ok=True); S.build(T, D, S.project(), WK/f'{NM}.in.3mf', NM); o = WK/f'{NM}.3mf'; o.unlink(missing_ok=True); r = S.cli(['--slice', '0', '--arrange', '0', '--orient', '0', '--export-3mf', o.name, f'{NM}.in.3mf']); log = (r.stdout+r.stderr).decode('utf8', 'replace'); assert o.exists(), log[-900:]
s = zipfile.ZipFile(o).read('Metadata/slice_info.config').decode(); g = S.gcode_net.run(o)[0]; (HERE/f'3mf/{NM}.3mf').write_bytes(o.read_bytes()); J = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), source='C3O_R.stl '+hashlib.sha256((HERE/'stl/C3O_R.stl').read_bytes()).hexdigest()[:8], sha256=hashlib.sha256(o.read_bytes()).hexdigest(), plate_g=g['weight'], net_g=g['net'], h=round(int(re.search(r'key="prediction" value="(\d+)"', s).group(1))/3600, 2), warn=re.findall(r'<warning [^>]*msg="([^"]*)"', s), parts={k: v['g'] for k, v in g['parts'].items()}); (HERE/'out/mouth.json').write_text(json.dumps(J, ensure_ascii=False, indent=1), encoding='utf8'); print(J)
