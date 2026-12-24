"""S7 용 보 모델 표 (유한요소 아님): 내려오는 속도 x 방향마다 카본관 응력·접이 관절 굽힘과, 같은 힘의 정적 값. python study_s7/beam_table.py -> study_s7/beam_table.json"""
import sys, json, datetime, time, pathlib; R = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(R.parent/'tools'))
import fea_global as F, fea_core as C, legs2 as L
V = (.3, .5, .75, 1., 1.39, 1.7); MU = .5; PAY = .32
WAY = {'곧게': (None, 0, 0), '옆': ((0, 1), 0, 0), '앞': ((-1, 0), 0, 0), '뒤': ((1, 0), 0, 0), '옆 기울+5': ((0, 1), 5, 0), '옆 기울-5': ((0, 1), -5, 0), '앞, 뒤먼저5': ((-1, 0), 0, 5), '뒤, 앞먼저5': ((1, 0), 0, -5)}
CHECK = {'5.0 km/h 옆으로, 마찰 0.7, 짐 300 g': (1.39, .7, (0, 1), .3), '3.6 km/h 곧게, 짐 300 g': (1., 0., None, .3)}
OPT = {'지금': (0., 10., 250.), '보강 +27 g': (120., 10., 250.)}
def one(f, M, v, mu, sv, ro=0, pi=0):
    m = mu if sv else 0.; return F.drop_sus(f, M, v, L.suscurve(m, .2, 8.), T=.3 if ro or pi else .22, slide=tuple(3.*a for a in sv) if sv else None, mu=m, roll=ro, pitch=pi)
def static(f, M, feet, sv):      # 발마다 1 N
    c = F.Case(f, M)
    for i, s in feet: c.add(('f', F.XF[i]), (F.LEG[i][0], s*121.5, F.ZG), (*([MU*a for a in sv] if sv else (0, 0)), 100.))
    return {k: v[0]/(100*len(feet)) for k, v in c.run().stress().items()}      # MPa / 전체 N (반올림 0.1 MPa / 100 N)
if __name__ == '__main__':
    t = time.time(); O = dict(made=datetime.datetime.now().isoformat(timespec='seconds'), git=F.P['git'], 속도=V, 마찰=MU, 표={}, 정적={}, 확인={}); Z = F.pipe(25, 23)['I']/12.5; ALL = [(i, s) for i in (0, 1) for s in (1, -1)]
    for nm, (h, d, sl) in OPT.items():
        F.CORE.update(half=h, d=d); F.SLEEVE['half'] = sl; f, _ = F.model()
        f.el = [(a, b, q, m, '관절 '+('앞' if f.X[a][0] < 207 else '뒤') if n == '붐관 Ø25/23 바깥쪽' and min(abs(f.X[a][0]-1.25), abs(f.X[a][0]-416.75)) < .01 else n) for a, b, q, m, n in f.el]
        M = F.masses(f)+[(('f', 235), (202.5, 0, -22.), PAY)]; O['관절_Nm_당_MPa'] = 1e3/Z; T = O['표'][nm] = {}
        for w, (sv, ro, pi) in WAY.items():
            for v in V:
                q = one(f, M, v, MU, sv, ro, pi); T[f'{w}|{v}'] = dict(g=q['땅반력_최대_g'], 발=q['발하나_최대N'], 눌림=q['눌림mm'], 관={a: b[0] for a, b in q['관'].items()})
            print(nm, w, round(time.time()-t), {a: b for a, b in T[f'{w}|1.39'].items()}, flush=True)
        for w in ('곧게', '옆', '앞', '뒤'): O['정적'][nm+'|'+w] = static(f, M, ALL, WAY[w][0])
        for w, ft in (('앞 한 발', [(0, 1)]), ('뒤 한 발', [(1, 1)])): O['정적'][nm+'|'+w] = static(f, M, ft, None)
        O['총N'] = sum(m[2] for m in M)*F.G0; ref = json.load(open(R.parent/'results_2m/drop_slide.json', encoding='utf8'))['결과']['지금 (속관 Ø18/14 × 500)' if nm == '지금' else '속관 그대로 + 그 속 Ø14/10 관 × 240']
        for k, (v, mu, sv, p) in CHECK.items(): q = one(f, M[:-1]+[(*M[-1][:2], p)], v, mu, sv); O['확인'][nm+'|'+k] = [q['관']['안쪽 스파 Ø20/18'][0], ref[k]['스파'][0]]; print(k, O['확인'][nm+'|'+k], flush=True)
    F.CORE.update(half=0., d=0.); F.SLEEVE['half'] = 250.; O['초'] = round(time.time()-t); json.dump(C.clean(O), open(R/'beam_table.json', 'w', encoding='utf8'), ensure_ascii=False, indent=1); print(O['초'], '초')
