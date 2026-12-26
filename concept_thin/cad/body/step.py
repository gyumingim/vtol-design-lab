"""STEP 내보내기 -> step/. B4, B5 는 진짜 곡면 (OCP), 나머지는 잘게 나눈 평면으로 된 입체 (겉모양이 수식이라 그물뿐). python step.py [이름 ...]"""
from body_lib import *; import occ_lib as K
from OCP.gp import gp_Pnt, gp_Trsf; from OCP.BRepBuilderAPI import BRepBuilderAPI_MakePolygon, BRepBuilderAPI_MakeFace, BRepBuilderAPI_Sewing, BRepBuilderAPI_MakeSolid, BRepBuilderAPI_Transform; from OCP.TopoDS import TopoDS; from OCP.STEPControl import STEPControl_Writer, STEPControl_AsIs; from OCP.TopExp import TopExp_Explorer; from OCP.TopAbs import TopAbs_SHELL
def faceted(m):
    q = m.to_mesh64(); V, T = q.vert_properties[:, :3], q.tri_verts; w = BRepBuilderAPI_Sewing(1e-5)
    for t in T:
        p = BRepBuilderAPI_MakePolygon(*[gp_Pnt(*map(float, V[i])) for i in t], True); f = BRepBuilderAPI_MakeFace(p.Wire(), True)
        if f.IsDone(): w.Add(f.Face())
    w.Perform(); e = TopExp_Explorer(w.SewedShape(), TopAbs_SHELL); return BRepBuilderAPI_MakeSolid(TopoDS.Shell_s(e.Current())).Solid()
def write(s, n): (HERE/'step').mkdir(exist_ok=True); w = STEPControl_Writer(); w.Transfer(s, STEPControl_AsIs); w.Write(str(HERE/f'step/{n}.step'))
for n in sys.argv[1:] or ['B4', 'B5', 'B0', 'B1', 'B2', 'B3', 'CF', 'CR', 'HB', 'HA', 'E1', 'E2', 'E3', 'E4', 'E5', 'E6', 'E7', 'B7F', 'B7R', 'B8F', 'B8R', 'B9F', 'B9R', 'B10F', 'B10R', 'B11A', 'B11B', 'B11C', 'B11D']:
    m = load(n)
    if n == 'B4': import nose; s = nose.mount()
    elif n == 'B5': import mounts; t = gp_Trsf(); t.SetValues(*[float(v) for v in mounts.tray_T().ravel()]); s = BRepBuilderAPI_Transform(mounts.B5(), t, True).Shape()
    else: c = m.simplify(.05); s = faceted(c)
    write(s, n); print(n, 'STEP 부피 차이 %', round((abs(K.vol(s))/m.volume()-1)*100, 3), round((HERE/f'step/{n}.step').stat().st_size/1e6, 1), 'MB', flush=True)
