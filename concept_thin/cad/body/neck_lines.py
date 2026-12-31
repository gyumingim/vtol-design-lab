"""얇은 목을 진짜 G-code 로 봄: python neck_lines.py -> 화면. 창 안의 채움 비율을 0.1 mm 칸으로, 층 방향은 비행기 x"""
from gcode_vox import *
def win(plate, n, b, h=.1):      # b = x0 x1 y0 y1 z0 z1 (비행기 좌표). -> 채움 비율 [x 층, y, z]. x 는 층 두께 0.2 칸
    import slice_all as SA; f = HERE/f'3mf/{plate}.3mf'; R, t = place(f, n); c = np.array(SA.posed(n).bounding_box()); off = np.array([(c[0]+c[3])/2, (c[1]+c[4])/2, c[2]]); seat(f, n, R, t, off); L = lines(f, frame='gcode'); P = lambda q: ((q-t)@R+off)@SA.posem(n)[:3, :3]; lo, hi = np.array(b[::2], float), np.array(b[1::2], float)
    m = P(np.c_[L[:, :2], L[:, 4]-.1]); e = P(np.c_[L[:, 2:4], L[:, 4]-.1]); L = L[((np.maximum(m, e) > lo-.6) & (np.minimum(m, e) < hi+.6)).all(1)]
    k = P(np.c_[L[:, :2], L[:, 4]-.1])[:, 0]; k = (k-lo[0])/.2 % 1; lo[0] += .2*(np.angle(np.exp(2j*np.pi*k).mean())/(2*np.pi)-.5)      # 층 가운데를 칸 가운데에 맞춤 (안 맞추면 빈 층이 생김)
    H_ = np.array([.2, h, h]); N = np.round((hi-lo)/H_).astype(int); D = np.zeros(N); a, c_ = L[:, :2], L[:, 2:4]; ln = np.maximum(np.linalg.norm(c_-a, axis=1), 1e-6); w = L[:, 5]/ln/.2; nr = np.c_[-(c_-a)[:, 1], (c_-a)[:, 0]]/ln[:, None]
    for l in range(len(L)):
        k = max(int(np.ceil(ln[l]/.04)), 1); s = (np.arange(k)+.5)/k; o = (np.arange(10)+.5)/10-.5; p = a[l]+np.outer(s, c_[l]-a[l]); p = (p[:, None]+(nr[l]*w[l])[None, None]*o[None, :, None]).reshape(-1, 2); j = np.floor((P(np.c_[p, np.full(len(p), L[l, 4]-.1)])-lo)/H_).astype(int); ok = ((j >= 0) & (j < N)).all(1); np.add.at(D, tuple(j[ok].T), L[l, 5]/len(p))
    return D/(.2*h*h), lo, H_, w
if __name__ == '__main__':
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, sys
    for tag, pl, n, b, xs in (('CF', '5_앞덮개', 'CF', (136, 150, -37, -28, 101.5, 106), (137, 141, 142, 144, 146, 148, 148.6, 149.3)), ('B0a', '1_코', 'B0', (-46, -37, 38, 50, 53, 66), (-45, -43, -42.3, -41.9, -41.5, -41.1, -40.7, -40.1)), ('B0b', '1_코', 'B0', (-46, -37, 38, 50, 73, 86), (-45, -43, -42.3, -41.9, -41.5, -41.1, -40.7, -40.1)), ('CRa', '6_뒤덮개', 'CR', (163, 182, -95, -86, 92.5, 99.5), (164.5, 167, 169, 171, 173, 175, 177, 179)), ('CRb', '6_뒤덮개', 'CR', (173, 181, 93, 100, 91.5, 98.5), (174, 175.5, 176, 176.6, 177.2, 177.8, 178.4, 179)), ('CRc', '6_뒤덮개', 'CR', (268, 278, -74, -60, 83, 89), (269, 271, 272.5, 273.1, 273.5, 273.9, 274.5, 275.5))):
        D, lo, H_, w = win(pl, n, b); m = load(n).transform(np.array([[0, 1., 0, 0], [0, 0, 1., 0], [1., 0, 0, 0]])); f, ax = plt.subplots(2, 4, figsize=(20, 11))
        for a, x in zip(ax.flat, xs):
            a.imshow(D[int((x-lo[0])/.2)].T, origin='lower', extent=b[2:6], cmap='Blues', vmin=0, vmax=1.2); [a.plot(*np.vstack([q, q[:1]]).T, 'r-', lw=.8) for q in m.slice(float(x)).to_polygons()]; a.set_xlim(b[2], b[3]); a.set_ylim(b[4], b[5]); a.set_title(f'{n} x {x}')
        plt.tight_layout(); plt.savefig(f'{sys.argv[1]}/neck_{tag}.png', dpi=60); plt.close(); print(tag, 'width', np.round(np.percentile(w, [5, 50, 95]), 2), 'fill', round(D.mean(), 3), flush=True)
