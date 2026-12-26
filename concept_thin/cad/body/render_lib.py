"""창 없이 그림: 점을 뿌려 깊이 버퍼로 그림 (cad/wingtail/render.py 와 같은 방식)"""
from body_lib import *; import trimesh; from PIL import Image, ImageDraw, ImageFont
FT = ImageFont.truetype('C:/Windows/Fonts/malgun.ttf', 22); PNG = HERE/'png'; PNG.mkdir(exist_ok=True)
def tri(m): q = m.to_mesh(); return q.vert_properties[:, :3].astype(float), q.tri_verts
def draw(items, cam, up, name, title, W=1500, H=900, clip=None, dens=16.):
    """items = [(Manifold, 색)], cam = 물체에서 눈 쪽"""
    f = np.array(cam, float); f /= np.linalg.norm(f); r = np.cross(up, f); r /= np.linalg.norm(r); u = np.cross(f, r); L = np.array([.35, .45, .85])@np.array([r, u, f]); I_ = [(tri(m if clip is None else m-clip), c) for m, c in items]; q = np.vstack([v for (v, _), _ in I_ if len(v)])@np.c_[r, u]; lo, hi = q.min(0), q.max(0); s = min((W-60)/(hi-lo)[0], (H-90)/(hi-lo)[1]); o = (lo+hi)/2; Zb = np.full(H*W, -1e9, np.float32); im = np.full((H*W, 3), 255, np.uint8)
    for (v, t), c in I_:
        if not len(t): continue
        m = trimesh.Trimesh(v, t, process=False); n = int(min(5e6, m.area*s*s*dens/6)); fn = m.face_normals
        for b in range(0, n, 500000):
            p, i = trimesh.sample.sample_surface(m, min(500000, n-b), seed=b); sh = .35+.65*np.clip(np.abs(fn[i]@L), 0, 1); x = ((p@r-o[0])*s+W/2).astype(int); y = (H/2+20-(p@u-o[1])*s).astype(int); k = (x >= 0) & (x < W) & (y >= 0) & (y < H); q_ = y[k]*W+x[k]; z = (p@f)[k].astype(np.float32); d = np.argsort(z); q_, z = q_[d], z[d]; w = z > Zb[q_]; col = (np.array(c)[None]*sh[:, None])[k][d].astype(np.uint8); Zb[q_[w]] = z[w]; im[q_[w]] = col[w]
    im = im.reshape(H, W, 3)
    I = Image.fromarray(im); ImageDraw.Draw(I).text((16, 10), title, fill=(20, 20, 20), font=FT); I.save(PNG/f'{name}.png')
def sheet(names, out, cols=2):
    A = [Image.open(PNG/f'{n}.png') for n in names]; w, h = A[0].size; S = Image.new('RGB', (w*cols, h*((len(A)+cols-1)//cols)), 'white'); [S.paste(a, (w*(i%cols), h*(i//cols))) for i, a in enumerate(A)]; S.resize((S.width*2//3, S.height*2//3)).save(PNG/f'{out}.png'); [(PNG/f'{n}.png').unlink() for n in names]
GREY, YEL, GRN, BLU, RED, BLK = (215, 222, 230), (245, 200, 70), (110, 190, 120), (120, 160, 230), (220, 90, 70), (70, 70, 78)
