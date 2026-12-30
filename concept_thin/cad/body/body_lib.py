"""몸통 CAD 도우미: 겉모양 그물 (geom.py) + 그물 불리언 (manifold3d). 좌표 mm.
이 파일을 부르면 코어 13 하나, 가장 낮은 우선순위, 메모리 2.7 GB 상한이 걸린다 (자식인 슬라이서도 같음)."""
import ctypes, pathlib, sys, json, numpy as np
_k = ctypes.WinDLL('kernel32', use_last_error=True)
_k.GetCurrentProcess.restype = ctypes.c_void_p; H_ = ctypes.c_void_p(_k.GetCurrentProcess())
_k.SetPriorityClass(H_, 0x40); _k.SetProcessAffinityMask(H_, ctypes.c_size_t(0x2000))      # 노트북 (lap.sh) 에서는 거기 실행기가 코어를 정함
class _B(ctypes.Structure): _fields_ = [('a', ctypes.c_int64), ('b', ctypes.c_int64), ('flags', ctypes.c_uint32), ('c', ctypes.c_size_t), ('d', ctypes.c_size_t), ('e', ctypes.c_uint32), ('f', ctypes.c_size_t), ('g', ctypes.c_uint32), ('h', ctypes.c_uint32)]
class _X(ctypes.Structure): _fields_ = [('b', _B), ('io', ctypes.c_uint64*6), ('pm', ctypes.c_size_t), ('jm', ctypes.c_size_t), ('pp', ctypes.c_size_t), ('pj', ctypes.c_size_t)]
def _cap(gb):
    _k.CreateJobObjectW.restype = ctypes.c_void_p; j = ctypes.c_void_p(_k.CreateJobObjectW(None, None)); x = _X(); x.b.flags = 0x200; x.jm = int(gb*2**30)
    return bool(_k.SetInformationJobObject(j, 9, ctypes.byref(x), ctypes.sizeof(x)) and _k.AssignProcessToJobObject(j, H_))
CAPPED = _cap(2.7)      # runjob.py 의 2.8 GB 안쪽
HERE = pathlib.Path(__file__).resolve().parent; CT = HERE.parents[1]; sys.path.insert(0, str(CT)); OUT = HERE/'out'
import geom as G, manifold3d as m3
from manifold3d import Manifold, CrossSection, Mesh
IF = json.load(open(CT/'cad/iface.json', encoding='utf8')); LAY = json.load(open(CT/'layout.json', encoding='utf8')); HOOP = LAY['inputs']['hoop']
_MV = json.load(open(HERE/'params.json', encoding='utf8'))['keel_move']; [h.update(z=q['z']) for h in IF['keel']['holes'] for q in _MV if h['x'] == q['x'] and h['k'] == q['k']]      # 배치 담당이 iface 에 넣기 전까지 옮긴 옆판 구멍
KC = json.load(open(HERE/'params.json', encoding='utf8'))['keel_c']; OLD_IF = IF['saddles']['y'] != 31.5
if OLD_IF:      # 개념 C 를 배치 담당이 넣기 전까지
    k_ = IF['keel']; IF['saddles'].update(x=[[34., 106.], [256., 328.]], y=31.5); k_.update(windows=[w for w in k_['windows'] if w['x'][0] != 20]); k_['holes'] = k_['holes']+[dict(k=n, x=x, z=z, d=3.4) for n, x, z in KC['holes']]
m3.set_circular_segments(96)
def F(p, hoop=None): return G.f_center(p, hoop=hoop)
def evalf(f, P, n=400000): return np.concatenate([f(P[i:i+n]) for i in range(0, len(P), n)]) if len(P) else np.zeros(0)
def isomesh(f, lo, hi, h, level=0., band=5., proj=2, tol=.012):
    """f = level 인 면의 닫힌 그물. h = (hx, hy, hz). 거친 칸으로 먼저 보고 면 근처만 자세히 셈"""
    from skimage.measure import marching_cubes; from scipy.interpolate import RegularGridInterpolator as R; from scipy.ndimage import map_coordinates
    lo, hi, h = (np.array(v, float) for v in (lo, hi, h)); c = 3.; ca = [np.arange(a-c, b+2*c, c) for a, b in zip(lo, hi)]; g = np.stack(np.meshgrid(*ca, indexing='ij'), -1); C = evalf(f, g.reshape(-1, 3)).reshape(g.shape[:3])-level
    ax = [np.arange(a, b+q, q) for a, b, q in zip(lo, hi, h)]; A = np.empty([len(a) for a in ax], np.float32)
    yy, zz = np.meshgrid(ax[1], ax[2], indexing='ij'); yi, zi = (yy-ca[1][0])/c, (zz-ca[2][0])/c
    for i, x in enumerate(ax[0]): A[i] = map_coordinates(C, [np.full(yy.shape, (x-ca[0][0])/c), yi, zi], order=1)
    for i in range(0, len(ax[0]), 40):
        B = A[i:i+40]; m = np.abs(B) < band; I = np.argwhere(m); P = np.c_[ax[0][i+I[:,0]], ax[1][I[:,1]], ax[2][I[:,2]]]; B[m] = evalf(f, P)-level
    Vv, T, _, _ = marching_cubes(np.pad(A, 1, constant_values=9.), 0., spacing=tuple(h)); del A; Vv = Vv-h+lo; g_ = lambda p: evalf(f, p)-level
    for _ in range(proj):
        n = np.stack([(g_(Vv+d)-g_(Vv-d))/.4 for d in np.eye(3)*.2], 1); s = -g_(Vv)[:,None]*n/((n**2).sum(1, keepdims=True)+1e-3); L = np.linalg.norm(s, axis=1, keepdims=True); Vv = Vv+s*np.minimum(1, h.min()*.4/np.maximum(L, 1e-9))
    Vv = np.clip(Vv, lo, hi); m = Manifold(Mesh(Vv.astype(np.float32), T[:, ::-1].astype(np.uint32)))
    if m.status() != m3.Error.NoError: raise RuntimeError(m.status())
    if m.volume() < 0: m = Manifold(Mesh(Vv.astype(np.float32), T.astype(np.uint32)))
    return m.simplify(tol)
def save(n, m): q = m.to_mesh64(); np.savez_compressed(OUT/f'{n}.npz', v=q.vert_properties[:, :3], f=q.tri_verts)      # 배정밀도: float32 로 저장하면 읽을 때 얇은 턱이 뭉개짐
def load(n): d = np.load(OUT/f'{n}.npz'); m = Manifold(m3.Mesh64(d['v'].astype(float), d['f'].astype(np.uint64))); assert m.status() == m3.Error.NoError, n; return m
_rp = np.random.default_rng(0).uniform((-100, -111, 40), (514, 111, 112), (6000, 3))      # 겉모양이 바뀌면 (점 6000개 값이 다르면) 면을 새로 셈
def _cache():
    v = F(_rp)
    for d in sorted(OUT.glob('cache_*')):
        if (d/'probe.npy').exists() and np.abs(np.load(d/'probe.npy')-v).max() < 1e-3: return d
    d = OUT/f'cache_{len(list(OUT.glob("cache_*")))+1}'; d.mkdir(parents=True); np.save(d/'probe.npy', v); return d
CACHE = _cache()
_mem = {}
def cached(n, f, lo, hi, h, lv=0., tol=.012, proj=2):
    if n in _mem: return _mem[n]
    p = CACHE/f'{n}.npz'
    if not p.exists(): q = isomesh(f, lo, hi, h, lv, tol=tol, proj=proj).to_mesh(); np.savez(p, v=q.vert_properties[:, :3], f=q.tri_verts); print('  면', n, flush=True)
    d = np.load(p); m = Manifold(Mesh(d['v'], d['f'])); assert m.status() == m3.Error.NoError; _mem[n] = m; return m
LO, HI = (-100.4, -112., 36.), (514., 112., 114.)
def outer(): return cached('outer', F, LO, HI, (1., 1., .5))
def lev(t): return cached(f'lev{t:.2f}', F, LO, HI, (1., 1., .5) if t < 1.05 else (1.3, 1.3, .7), -t, .012 if t < 1.05 else .03)      # 겉에서 t 안쪽 면까지 속이 찬 몸
def layer(a, b): return (outer() if a == 0 else lev(a))-lev(b)      # 겉에서 a~b 깊이의 층
def field(n, g): return cached(n, g, LO, HI, (1.3, 1.3, .7), tol=.03, proj=1)
def ramp(xs): return field(f'ramp{xs:g}', lambda p: F(p)+p[:,0]-xs+1)      # 빼면: xs 부터 45도로 깊어짐 (+x 가 인쇄 위)
def bev(x0): return field(f'bev{x0:g}', lambda p: np.maximum(-(p[:,0]-x0-np.minimum(F(p), 0)), x0-12-p[:,0]))      # x >= x0 + (겉에서 깊이 만큼 앞으로)
def zskin(x, y, top=True):      # 겉면 높이
    z = np.arange(40, 112, .02); f = F(np.c_[np.full(len(z), x), np.full(len(z), y), z]); i = np.where(f <= 0)[0]; return float(z[i.max() if top else i.min()])
def box(a, b): a, b = np.minimum(a, b), np.maximum(a, b); return Manifold.cube(tuple(float(v) for v in b-a)).translate(tuple(float(v) for v in a))
def cyl(a, b, d, d2=None, n=0):
    a, b = np.array(a, float), np.array(b, float); L = np.linalg.norm(b-a); z = (b-a)/L; x = np.cross([0, 1., 0] if abs(z[1]) < .9 else [1., 0, 0], z); x /= np.linalg.norm(x); y = np.cross(z, x)
    return Manifold.cylinder(float(L), d/2, (d if d2 is None else d2)/2, n).transform(np.c_[x, y, z, a])
def prism(pts, axis, a, b):
    """axis 방향으로 a~b 뽑음. pts = 나머지 두 축 (x: y,z / y: x,z / z: x,y)"""
    p = np.array(pts, float); s = np.sum(p[:,0]*np.roll(p[:,1], -1)-np.roll(p[:,0], -1)*p[:,1]); p = p if s > 0 else p[::-1]; m = Manifold.extrude(CrossSection([p]), float(b-a))
    M = {'z': [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, a]], 'x': [[0, 0, 1, a], [1, 0, 0, 0], [0, 1, 0, 0]], 'y': [[1, 0, 0, 0], [0, 0, -1, b], [0, 1, 0, 0]]}[axis]; return m.transform(np.array(M, float))
def union(L): return Manifold.batch_boolean(list(L), m3.OpType.Add)
def mir(m): return m.mirror((0, 1, 0))
def both(m): return m+mir(m)
RHO = 1.24e-3
def box2(a, h, L=2.0):      # 정확히 한 변 2.0 mm, 칸 가운데에 맞춘 상자의 평균 (양 끝 칸은 걸친 만큼). 0.667 mm = 3 칸, 0.5 mm = .5 1 1 1 .5
    from scipy.ndimage import correlate1d as c1; w = L/h; r = max(0, int(np.ceil((w-1)/2-1e-3))); k = np.clip((w+1)/2-np.abs(np.arange(-r, r+1)), 0, 1.); k /= k.sum()
    for ax in range(3): a = c1(a, k, axis=ax, mode='constant')
    return a
