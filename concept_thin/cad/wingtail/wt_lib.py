"""OCP 도우미 (불리언, 다각형, 원통). 좌표 mm."""
import ctypes, numpy as np; ctypes.windll.kernel32.SetProcessAffinityMask(ctypes.c_void_p(-1), ctypes.c_size_t(0x8000)); ctypes.windll.kernel32.SetPriorityClass(ctypes.c_void_p(-1), 0x40)      # 코어 15, 가장 낮은 우선순위 (사용자 컴퓨터가 끊기지 않게)
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse, BRepAlgoAPI_Common
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCone, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism, BRepPrimAPI_MakeSphere
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakePolygon, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeWire, BRepBuilderAPI_Transform
from OCP.BRepOffsetAPI import BRepOffsetAPI_ThruSections
from OCP.GeomAPI import GeomAPI_Interpolate
from OCP.TColgp import TColgp_HArray1OfPnt
from OCP.TopTools import TopTools_ListOfShape
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_SOLID
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt, gp_Vec, gp_Dir, gp_Ax2, gp_Trsf, gp_Ax1
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.BRep import BRep_Tool
from OCP.TopAbs import TopAbs_FACE, TopAbs_REVERSED
from OCP.TopLoc import TopLoc_Location
V = lambda *a: np.array(a, float)
P3 = lambda p: gp_Pnt(*map(float, p))
unit = lambda v: np.asarray(v, float)/np.linalg.norm(v)
def lst(a): L = TopTools_ListOfShape(); [L.Append(s) for s in a]; return L
def _op(cls, a, b):
    if not isinstance(a, (list, tuple)): a = [a]
    o = cls(); o.SetArguments(lst(a)); o.SetTools(lst(b)); o.SetRunParallel(False); o.SetFuzzyValue(1e-5); o.Build(); assert o.IsDone(); return o.Shape()
def cut(a, *b): return _op(BRepAlgoAPI_Cut, a, b) if b else a
def fuse(a, *b):
    if not b: return a
    o = BRepAlgoAPI_Fuse(); o.SetArguments(lst([a])); o.SetTools(lst(b)); o.SetFuzzyValue(1e-5); o.Build(); assert o.IsDone(); return o.Shape()
def common(a, b): return _op(BRepAlgoAPI_Common, a, [b])
def solids(s):
    e = TopExp_Explorer(s, TopAbs_SOLID); o = []
    while e.More(): o.append(TopoDS.Solid_s(e.Current())); e.Next()
    return o
def vol(s): g = GProp_GProps(); BRepGProp.VolumeProperties_s(s, g); return g.Mass()
def one(s, tol=1.):      # 가장 큰 덩어리 하나, 부스러기가 크면 알림
    q = sorted(solids(s), key=vol, reverse=True); r = [vol(i) for i in q[1:]]
    if sum(r) > tol: print('  부스러기 버림 mm3', np.round(r, 1))
    return q[0]
def valid(s): return BRepCheck_Analyzer(s).IsValid()
def prism(pts, vec):
    m = BRepBuilderAPI_MakePolygon(); [m.Add(P3(p)) for p in pts]; m.Close(); return BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(m.Wire(), True).Face(), gp_Vec(*map(float, vec))).Shape()
def box(a, b): return prism([(a[0], a[1], a[2]), (b[0], a[1], a[2]), (b[0], b[1], a[2]), (a[0], b[1], a[2])], (0, 0, b[2]-a[2]))
def cyl(a, b, d, d2=None):
    a, b = V(*a), V(*b); L = np.linalg.norm(b-a); ax = gp_Ax2(P3(a), gp_Dir(*unit(b-a))); d2 = d if d2 is None else d2
    return (BRepPrimAPI_MakeCylinder(ax, d/2, L) if abs(d-d2) < 1e-6 else BRepPrimAPI_MakeCone(ax, d/2, d2/2, L)).Shape()
def ball(c, d): return BRepPrimAPI_MakeSphere(P3(c), d/2).Shape()
def path(pts, d): return [cyl(a, b, d) for a, b in zip(pts[:-1], pts[1:])]+[ball(p, d) for p in pts[1:-1]]
def spline(pts):
    h = TColgp_HArray1OfPnt(1, len(pts)); [h.SetValue(i+1, P3(p)) for i, p in enumerate(pts)]; g = GeomAPI_Interpolate(h, False, 1e-7); g.Perform(); return BRepBuilderAPI_MakeEdge(g.Curve()).Edge()
def section_wire(up, lo):      # up, lo: 앞전 -> 뒷전 점. 앞전은 같은 점
    m = BRepBuilderAPI_MakeWire(); m.Add(spline(np.vstack([up[::-1], lo[1:]]))); m.Add(BRepBuilderAPI_MakeEdge(P3(lo[-1]), P3(up[-1])).Edge()); return m.Wire()
def loft(wires):
    t = BRepOffsetAPI_ThruSections(True, True, 1e-6); t.CheckCompatibility(False); [t.AddWire(w) for w in wires]; t.Build(); s = solids(t.Shape())[0]
    if vol(s) < 0: s.Reverse()
    return s
def mirror_y(s): t = gp_Trsf(); t.SetMirror(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 1, 0))); return BRepBuilderAPI_Transform(s, t, True).Shape()
def move(s, M):      # 3x4 (회전 + 이동)
    t = gp_Trsf(); t.SetValues(*[float(v) for v in np.asarray(M)[:3].reshape(-1)]); return BRepBuilderAPI_Transform(s, t, True).Shape()
class Frame:      # o + x X + y Y + z Z
    def __init__(s, o, X, Z): s.o = np.asarray(o, float); s.Z = unit(Z); X = np.asarray(X, float); s.X = unit(X-s.Z*(X@s.Z)); s.Y = np.cross(s.Z, s.X)
    def p(s, x, y, z): return s.o+x*s.X+y*s.Y+z*s.Z
    def box(s, x0, x1, y0, y1, z0, z1): return prism([s.p(x0, y0, z0), s.p(x1, y0, z0), s.p(x1, y1, z0), s.p(x0, y1, z0)], s.Z*(z1-z0))
    def poly_xz(s, pts, y0, y1): return prism([s.p(x, y0, z) for x, z in pts], s.Y*(y1-y0))
    def poly_xy(s, pts, z0, z1): return prism([s.p(x, y, z0) for x, y in pts], s.Z*(z1-z0))
    def cyl(s, a, b, d, d2=None): return cyl(s.p(*a), s.p(*b), d, d2)
    def local(s, P): return (np.asarray(P)-s.o)@np.array([s.X, s.Y, s.Z]).T
def mesh(s, tol=.02, ang=.06):
    """매니폴드 삼각형 그물 (면 경계 점을 합침)"""
    import trimesh, manifold3d as m3
    from OCP.BRepTools import BRepTools
    BRepTools.Clean_s(s); BRepMesh_IncrementalMesh(s, tol, False, ang, False); Vv, T = [], []; n = 0; e = TopExp_Explorer(s, TopAbs_FACE)
    while e.More():
        f = TopoDS.Face_s(e.Current()); loc = TopLoc_Location(); t = BRep_Tool.Triangulation_s(f, loc); tr = loc.Transformation()
        if t is not None:
            Vv += [(q.X(), q.Y(), q.Z()) for q in (t.Node(i+1).Transformed(tr) for i in range(t.NbNodes()))]; k = [t.Triangle(i+1).Get() for i in range(t.NbTriangles())]
            r = f.Orientation() == TopAbs_REVERSED; T += [(n+a-1, n+(c if r else b)-1, n+(b if r else c)-1) for a, b, c in k]; n += t.NbNodes()
        e.Next()
    q = trimesh.Trimesh(np.array(Vv), np.array(T), process=False); q.merge_vertices(digits_vertex=5); q.update_faces(q.nondegenerate_faces()); return q
