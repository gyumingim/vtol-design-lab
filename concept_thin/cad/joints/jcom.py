"""공용: 매니폴드 도구, 저장 (STL 출력 자세, STEP, out/이름.pkl). 비행기 자리 좌표 mm."""
import json, pickle, pathlib, datetime, numpy as np, manifold3d as m3, trimesh
import jlib as L, jgeom as J; G = J.G; HERE = pathlib.Path(__file__).resolve().parent; C = json.load(open(HERE/'params.json', encoding='utf8')); IF = json.load(open(HERE.parent/'iface.json', encoding='utf8'))
for d in ('stl', 'step', 'out', 'png', '3mf'): (HERE/d).mkdir(exist_ok=True)
SEG = 128
def man(v, f=None):
    if f is None: v, f = (v.vertices, v.faces) if hasattr(v, 'vertices') else v
    m = m3.Manifold(m3.Mesh(np.asarray(v, np.float32), np.asarray(f, np.uint32))); assert m.status() == m3.Error.NoError, m.status(); return m
def arr(m): q = m.to_mesh(); return np.asarray(q.vert_properties[:, :3], float), np.asarray(q.tri_verts)
def brep(s, tol=.01, ang=.05):      # 너무 가는 삼각형 때문에 안 닫히면 조금 성기게 다시
    for k in (1, 1.25, 1.6, 2., 2.6, 3.2):
        try: return man(L.mesh(s, tol*k, ang*k))
        except AssertionError as e: print('  그물 다시', round(tol*k, 4), e, flush=True)
    raise SystemExit('닫힌 그물을 못 만듦')
def _to(m, a, b):      # z 축 -> a→b
    a, b = np.asarray(a, float), np.asarray(b, float); z = (b-a)/np.linalg.norm(b-a); h = np.array([0, 1., 0]) if abs(z[1]) < .9 else np.array([1., 0, 0]); x = np.cross(h, z); x /= np.linalg.norm(x); y = np.cross(z, x); return m.transform(np.c_[x, y, z, a])
def cyl(a, b, d, d2=None): a, b = np.asarray(a, float), np.asarray(b, float); return _to(m3.Manifold.cylinder(float(np.linalg.norm(b-a)), d/2, (d if d2 is None else d2)/2, SEG), a, b)
def ball(p, d): return m3.Manifold.sphere(d/2, 48).translate([float(v) for v in p])
def box(a, b): return m3.Manifold.cube([float(q-p) for p, q in zip(a, b)]).translate([float(v) for v in a])
def path(P, d): s = [ball(p, d) for p in P]; return m3.Manifold.batch_boolean([m3.Manifold.batch_hull([a, b]) for a, b in zip(s, s[1:])], m3.OpType.Add)
def add(*m): return m3.Manifold.batch_boolean(list(m), m3.OpType.Add)
def mir(m): return m.mirror([0, 1, 0])
def one(m, tol=2.):
    q = sorted(m.decompose(), key=lambda i: -i.volume()); r = sum(i.volume() for i in q[1:]); r > tol and print('  부스러기 버림 mm3', round(r, 1)); return q[0]
def faceted_step(m, name, tol, sew=1e-4):
    """겉이 식 (거리 함수) 으로만 있는 부품: 삼각형 면으로 된 닫힌 STEP. tol = 줄인 오차 mm"""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Sewing, BRepBuilderAPI_MakeSolid, BRepBuilderAPI_MakePolygon, BRepBuilderAPI_MakeFace; from OCP.TopAbs import TopAbs_SHELL
    v, f = arr(m.simplify(tol)); sw = BRepBuilderAPI_Sewing(sew)
    for t in f:
        p = v[t]
        if np.linalg.norm(np.cross(p[1]-p[0], p[2]-p[0])) < 1e-7: continue
        k = BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakePolygon(*[L.P3(q) for q in p], True).Wire(), True)
        if k.IsDone(): sw.Add(k.Face())
    sw.Perform(); e = L.TopExp_Explorer(sw.SewedShape(), TopAbs_SHELL); s = BRepBuilderAPI_MakeSolid(L.TopoDS.Shell_s(e.Current())).Solid()
    if L.vol(s) < 0: s.Reverse()
    r = dict(tris=len(f), free_edges=sw.NbFreeEdges(), vol_err_pct=round(100*(L.vol(s)/m.volume()-1), 3)); write_step(s, name); return r
def _fs(m, n, tol):
    for k, w in ((1, 1e-4), (1, 5e-3), (.8, 5e-3), (1.3, 5e-3)):
        r = dict(kind='faceted', tol=round(tol*k, 3), **faceted_step(m, n, tol*k, w))
        if not r['free_edges']: break
    return r
def write_step(s, n):
    from OCP.STEPControl import STEPControl_Writer, STEPControl_AsIs; from OCP.Message import Message, Message_Gravity
    for p in Message.DefaultMessenger_s().Printers(): p.SetTraceLevel(Message_Gravity.Message_Fail)
    w = STEPControl_Writer(); w.Transfer(s, STEPControl_AsIs); w.Write(str(HERE/f'step/{n}.step'))
def save(name, m, R, mods=(), step=None, steptol=.04, note='', **meta):
    """m = 비행기 자리 매니폴드, R = 행 (출력 x, y, z), mods = [(이름, 매니폴드, 종류)], step = OCC 모양 (없으면 삼각형 면)"""
    R = np.asarray(R, float); assert abs(np.linalg.det(R)-1) < 1e-6, name; import io
    for e in (.003, .003, .006, .01, .015):      # STL 로 썼다 읽어도 닫혀 있을 때까지 (아주 가는 삼각형 없앰)
        m = man(arr(m)).simplify(e); v, f = arr(m); t = trimesh.Trimesh(v@R.T, f, process=False); off = -np.array([*t.bounds.mean(0)[:2], t.bounds[0][2]]); t.apply_translation(off)
        if trimesh.load(io.BytesIO(t.export(file_type='stl')), file_type='stl').is_watertight: break
    else: print('!! STL 을 다시 읽으면 안 닫힘', name)
    t.export(HERE/f'stl/{name}.stl'); M = []
    for n, q, c in mods:
        if (q^m).volume() < 3: continue
        a, b = arr(q); M.append((n, a@R.T+off, b, c))
    M.sort(key=lambda q: ORDER.index(q[3]))
    s = (write_step(step, name) or dict(kind='brep')) if step is not None else _fs(m, name, steptol)
    pickle.dump(dict(name=name, air=(v, f), R=R, off=off, mods=M, step=s, meta=meta, made=datetime.datetime.now().isoformat(timespec='seconds')), open(HERE/f'out/{name}.pkl', 'wb')); print(f'{name:12s}', t.extents.round(1), round(m.volume()/1e3, 2), 'cm3', '닫힘' if t.is_watertight else '!! 안 닫힘', 'STEP', s, note, flush=True)
ORDER = ('sparse', 'wall2', 'wall3', 'wall4', 'dense', 'ring', 'solid')      # 슬라이서는 뒤에 적힌 것이 이김: 약한 것부터, 꽉 채움이 맨 뒤
