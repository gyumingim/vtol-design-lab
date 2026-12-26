"""다리 축을 따라 눌리는 착지 계산 (부싱 마찰 포함)"""
import numpy as np, glass
from glass import body, ex, g0
def geo(q):
    f = np.array([(a[0], s*a[1], a[2]) for a in q['foot'] for s in (1, -1)], float); b = np.array([(q['bar_x'][i], s*q['bar_y'], q['bar_z'][i]) for i in (0, 1) for s in (1, -1)], float); a = b-f; return f, b, a/np.linalg.norm(a, axis=1)[:,None]
def force(q, x):      # 스프링 (x = 눌림 - 찌그러짐, mm)
    return np.where(x > 0, q['pre']*np.clip(x/.5, 0, 1)+q['k']*x+300.*np.maximum(x-q['stroke'], 0), 0.)
def fall(q, pt, cs, T=.2, dt=4e-5, mf=None, every=10, fpk=1., mub=.15, chk=None, zeta=.01, lossless=False, fb=None):
    n = len(cs); g_ = lambda k, d: np.array([float(c.get(k, d)) for c in cs]); M, c, r, I = body(pt); Ii = np.linalg.inv(I); mf = np.full(4, q['foot_g']/1e3) if mf is None else mf; F0, B0, ax = geo(q); f = F0/1e3-c; ks = g_('ks', 1)[:,None]; C = glass.CHK if chk is None else chk
    p, a = np.radians(g_('pitch', 0)), np.radians(g_('roll', 0)); O, E1 = 0*p, 0*p+1; m3 = lambda *R: np.stack([np.stack(x, 1) for x in R], 1); R = m3((np.cos(p), O, np.sin(p)), (O, E1, O), (-np.sin(p), O, np.cos(p)))@m3((E1, O, O), (O, np.cos(a), -np.sin(a)), (O, np.sin(a), np.cos(a)))
    pf = f@np.transpose(R, (0, 2, 1)); X = np.zeros((n, 3)); X[:,2] = -pf[:,:,2].min(1); pf = pf+X[:,None]; V = np.stack([g_('vx', 0), g_('vy', 0), -g_('v', 2.)], 1); w = np.zeros((n, 3)); vf = np.repeat(V[:,None], 4, 1); mu = np.array([np.broadcast_to(c_.get('mu', 0.), 4) for c_ in cs]).astype(float); snag = mu > 2
    H = {k: [] for k in ('A', 'al', 'w', 'F', 'd', 'N', 'fr', 'vh', 'X', 'zf', 'E', 's', 'zt')}; clr = np.full((n, len(C)), 9.); hit = np.full(n, np.inf); hw = np.full(n, -1); Kg = 6e4; cg = 2*.5*np.sqrt(Kg*mf); cp = 2*.05*np.sqrt(q['ku']*1e3*mf)[None,:,None]; cr = np.zeros((n, 4)); smx = cr.copy(); lim = q['fp']*fpk
    for i in range(int(T/dt)):
        d = np.einsum('nki,nij->nkj', pf-X[:,None], R)-f; vr = np.einsum('nki,nij->nkj', vf-V[:,None], R)-np.cross(w[:,None], f+d); s = (d*ax).sum(2)*1e3; vs = (vr*ax).sum(2); per = d-s[:,:,None]/1e3*ax; vp = vr-vs[:,:,None]*ax
        F = force(q, s-cr)
        if not lossless: Fk = lim/ks; ov = (F > Fk) & (cr < q['crush']); xl = q['stroke']+np.maximum(Fk-q['pre']-q['k']*q['stroke'], 0)/(300.+q['k']); xl = np.where(Fk < q['pre']+q['k']*q['stroke'], (Fk-q['pre'])/q['k'], xl); cr = np.where(ov, np.clip(s-xl, cr, q['crush']), cr); F = force(q, s-cr)
        F = F*ks+np.where(s < 0, 200*s, 0); smx = np.maximum(smx, s); Fp = q['ku']*1e3*per*ks[:,:,None]+cp*vp
        Fl = F[:,:,None]*ax+Fp; Fw = np.einsum('nki,nji->nkj', Fl, R); N = np.where(pf[:,:,2] < 0, np.maximum(-Kg*pf[:,:,2]-cg*vf[:,:,2], 0), 0)
        # 부싱 마찰: 반력 두 곳 = 옆힘 x (1 + 2 x 나온 길이 / 겹침). 정지 마찰까지 풀리게 충격량으로 셈
        ou = np.maximum(q['ext']-s, 5); lap = q['lap']+np.maximum(s-cr, 0) if q.get('lap_grow', True) else q['lap']; Rb = np.linalg.norm(Fp, axis=2)*(1+2*ou/lap); fm = 0*Rb if lossless else (q['fric']*(s > 0)+mub*Rb)
        a_ = -Fw/mf[None,:,None]; a_[:,:,2] += N/mf-g0
        # 땅 마찰과 부싱 마찰을 함께: 두 번 번갈아 품
        aw = np.einsum('kj,nij->nki', ax, R); vb = V[:,None]+np.einsum('nkj,nij->nki', np.cross(w[:,None], f+d), R); v0 = vf+a_*dt; Jb = np.zeros((n, 4)); Jg = np.zeros((n, 4, 2))
        for _ in range(3):
            vv = v0.copy(); vv[:,:,:2] += Jg/mf[None,:,None]; rel = ((vv-vb)*aw).sum(2); Jb = np.clip(rel*mf, -fm*dt, fm*dt); vv = v0-(Jb/mf)[:,:,None]*aw; h = vv[:,:,:2]; sp = np.hypot(h[...,0], h[...,1]); cap = mu*N*dt; Jg = -h*np.minimum(cap/np.maximum(sp, 1e-12), mf)[:,:,None]
        if fb and snag.any(): b_ = snag & (np.hypot(Jg[...,0], Jg[...,1])/dt > fb); mu = np.where(b_, .4, mu); snag &= ~b_
        Fl = Fl+(Jb/dt)[:,:,None]*ax; Fw = Fw+(Jb/dt)[:,:,None]*aw; vf = v0-(Jb/mf)[:,:,None]*aw; vf[:,:,:2] += Jg/mf[None,:,None]
        A = Fw.sum(1)/M; al = (np.cross(f+d, Fl).sum(1)-np.cross(w, w@I))@Ii
        if i % every == 0:
            z = X[:,2:3]+((C-c)@R.transpose(0, 2, 1))[:,:,2]; live = np.isinf(hit); clr = np.where(live[:,None], np.minimum(clr, z), clr); b_ = live & (z.min(1) < 0); hit[b_] = i*dt; hw[b_] = z.argmin(1)[b_]; Kr = .5*np.einsum('ni,ij,nj->n', w, I, w); x = np.maximum(s, 0); es = q['pre']*np.where(x < .5, x*x, x-.25)+.5*q['k']*x*x+150*np.maximum(x-q['stroke'], 0)**2+np.where(s < 0, 100*s*s, 0)
            for k, v in dict(A=np.einsum('ni,nij->nj', A, R), al=al, w=w, F=Fl, d=d, N=N, fr=np.hypot(Jg[...,0], Jg[...,1])/dt, vh=np.hypot(vf[...,0], vf[...,1]), X=X, s=s, zt=z[:,1], zf=pf[:,:,2], E=.5*M*(V**2).sum(1)+Kr+M*g0*X[:,2]+(.5*mf*(vf**2).sum(2)+mf*g0*pf[:,:,2]+es/1e3*ks+.5*q['ku']*1e3*(per**2).sum(2)*ks+.5*Kg*np.minimum(pf[:,:,2], 0)**2).sum(1)).items(): H[k].append(v.copy())
        pf = pf+vf*dt; V = V+(A-[0, 0, g0])*dt; X = X+V*dt; w = w+al*dt; R = R@ex(w*dt)
    H = {k: np.array(v) for k, v in H.items()}; return dict(H, M=M, c=c, r=r, m=pt[:,0], I=I, f=f, clr=clr*1e3, hit=hit, hw=hw, dt=dt*every, cs=cs, mf=mf, crush=cr, stroke=smx, ax=ax)
