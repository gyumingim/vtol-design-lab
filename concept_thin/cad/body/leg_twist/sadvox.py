"""안장 G-code -> 채움 칸 (비행기 좌표 x, y, z). python ../../runjob.py 13 sadvox.py h 나갈폴더"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1])); from gcode_vox import *; import legparts as LG, hashlib
h = float(sys.argv[1]); o = pathlib.Path(sys.argv[2])
for i, n in enumerate(('B7F', 'B7R')):
    D, lo, _ = vox('8_안장', n, h); F_ = vox('8_안장', n, h, lambda t: t == 'Sparse infill')[0]; from scipy.ndimage import maximum_filter as mf; thin = mf(F_, 3) < .6; g0 = D.sum(); D = np.clip(D-np.where(thin, F_, 0), 0, 1); print('뺀 성긴 속채움 g (양쪽)', round(float((g0-D.sum())*h**3*RHO), 1), '남은', round(float(D.sum()*h**3*RHO), 1), '남은 속채움 (꽉 찬 상자)', round(float(np.where(thin, 0, F_).sum()*h**3*RHO), 1)); hi = lo+h*np.array(D.shape); D = np.clip(D, 0, 1)      # 인쇄 자세 (x, -z, y) -> (x, y, z)
    M = D.transpose(0, 2, 1)[:, :, ::-1]; l2 = np.array([lo[0], lo[2], -hi[1]])
    j = int(round((0-l2[1])/h)); off = l2[1]+j*h; M = M[:, j:]; l2[1] = 0.      # y = 0 에서 자름 (어긋남 off 는 반 칸 아래)
    np.savez_compressed(o/f'{n}_{h:g}.npz', D=M.astype(np.float32), lo=l2, h=h, off=off, bolts=np.array([[x, LG.FEET[x]['z'], LG.FEET[x]['a'], LG.seatw(x)] for x in LG.bolts(i)]), bar=np.array([LG.H['bar_x'][i], LG.H['bar_z'][i]]), foot=np.array(LG.H['foot'][i]), sha=hashlib.sha256((HERE/'3mf/8_안장.3mf').read_bytes()).hexdigest()); print(n, M.shape, 'g half', round(float(M.sum()*h**3*RHO), 1), 'off', round(off, 3), flush=True)
