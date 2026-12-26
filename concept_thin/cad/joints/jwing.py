"""날개 안쪽 단면과 매끈한 겉 (y 110~411). 단면은 geom.sec3, 뒷전 두께 규칙은 geom.f_wing 과 같음. python jwing.py = 겉면 오차 시험"""
from jcom import *
W = C['wing']; SA, SB = (np.array(q) for q in G.SPAR_AX)
def osp(y): return SA+(SB-SA)*(y-SA[1])/(SB[1]-SA[1])
def wsec(y, n=81):
    a, b = G.sec3(y); t = np.linspace(0, np.pi, 49); tt = np.linspace(0, np.pi, n); A, B = (np.c_[np.interp(tt, t, q[:, 0]), np.full(n, float(y)), np.interp(tt, t, q[:, 2])] for q in (a, b))
    m, h = (A[:, 2]+B[:, 2])/2, (A[:, 2]-B[:, 2])/2; u = (1-np.cos(tt))/2; h0 = max(W['te_min']/2, .6*float(np.clip((160-y)/50, 0, 1))); f = np.maximum(h, h0*np.clip((u-.8)/.12, 0, 1)); A[:, 2], B[:, 2] = m+f, m-f; B[0] = A[0]; return A, B
def loft(ys):
    from OCP.BRepOffsetAPI import BRepOffsetAPI_ThruSections; t = BRepOffsetAPI_ThruSections(True, False, 1e-5); t.CheckCompatibility(False); t.SetMaxDegree(3); [t.AddWire(L.section_wire(*wsec(y))) for y in ys]; t.Build(); s = L.solids(t.Shape())[0]
    if L.vol(s) < 0: s.Reverse()
    return s
def pdist(P, polys):      # 2D 점 -> 닫힌 다각형들까지 거리
    A = np.vstack(polys); B = np.vstack([np.roll(q, -1, 0) for q in polys]); D = B-A; k = np.maximum((D*D).sum(1), 1e-12); o = []
    for p in P: t = np.clip(((p-A)*D).sum(1)/k, 0, 1); o.append(np.sqrt((((A+t[:, None]*D)-p)**2).sum(1).min()))
    return np.array(o)
def dev(m, ys):      # 겉면이 기준 단면에서 벗어난 최대 mm (뒤 12 % 는 뒷전 두께 규칙이라 뺌)
    r = m.transform(np.array([[1., 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0]])*np.array([[1], [1], [1]])); o = 0      # (x, z, y): 거울이라 넓이 부호만 바뀜
    for y in ys: q = [np.asarray(c) for c in r.slice(float(y)).to_polygons()]; P = np.vstack([s[2:int(len(s)*.75)][:, [0, 2]] for s in G.sec3(y)]); o = max(o, float(pdist(P, q).max()))
    return o
Y1, Y2 = np.linspace(110, 155, 7), [155, 168, 185, 206, 232, 268, 310, 355]
if __name__ == '__main__':
    import sys, time; ys = Y1 if sys.argv[1] == '1' else Y2; t = time.time(); s = loft(ys); print('loft', round(time.time()-t, 1), flush=True); m = brep(s, .015, .08); print(L.valid(s), m.num_tri(), round(m.volume()/1e3, 1), '벗어남', round(dev(m, np.linspace(ys[0]+2, ys[-1]-2, 9)), 3), round(time.time()-t, 1), flush=True)
