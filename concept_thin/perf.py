"""앞 프롭 추력·전류·상승 여유 (손 계산급). 모터 = AT3520 KV550 제조사 표 (6S 22 V, 13x6.5 100 %: 9252 rpm, 34.9 A, 0.667 N·m) 에 맞춘 식, 프롭 = APC 계산 자료.
항력은 부품마다 (항력계수 x 넓이) 를 더한 추정. 실제보다 ±30 % 다를 수 있음."""
import json, numpy as np, geom as G
KT, KV, RE, I0 = .667/(34.89-1.1), 60/(2*np.pi*(.667/(34.89-1.1))), 0., 1.1; RE = (22-9252/KV)/34.89
A = json.load(open(G.HERE/'apc_props.json', encoding='utf8'))['props']; DIA = {'13x65E': .3302, '13x8E': .3302, '12x6E': .3048}
def full(prop, v, U=22.):      # 스로틀 100 % 에서 회전수·추력·전류
    J, ct, cp = np.array(A[prop]).T; D = DIA[prop]; lo, hi = 1000., 16000.
    for _ in range(50):
        n = (lo+hi)/2; j = v/(n/60*D); q = np.interp(j, J, cp, right=0.)*1.225*(n/60)**2*D**5/2/np.pi; I = q/KT+I0; lo, hi = (n, hi) if KV*(U-RE*I) > n else (lo, n)
    return n, np.interp(v/(n/60*D), J, ct, right=0.)*1.225*(n/60)**2*D**4, I
def need(prop, v, T):      # 추력 T 를 내는 전류 (22 V 배터리 쪽)
    J, ct, cp = np.array(A[prop]).T; D = DIA[prop]; n = np.linspace(2000, 14000, 2000); t = np.interp(v/(n/60*D), J, ct, right=0.)*1.225*(n/60)**2*D**4; k = int(np.argmax(t > T)); n = n[k]; q = np.interp(v/(n/60*D), J, cp)*1.225*(n/60)**2*D**5/2/np.pi; I = q/KT+I0; return I*(n/KV+RE*I)/22/.95
def currents(M):      # 전류 예산 (A, 배터리 쪽). 리프트 = parts/parts.json 의 7046 g 때 값을 무게^1.5 로 옮김. 앞 모터 = 13x8 식, 스로틀 s 면 배터리 전류 = s x 모터 전류
    k = (M/7046)**1.5; hov, clm = 44*k, 65*k; nose = lambda s, v, U=22.: full('13x8E', v, U*s)[2]*s; n1 = max(nose(1, 0), nose(1, 70/3.6)); n7 = max(nose(.7, 0), nose(.7, 70/3.6)); r = lambda v: round(float(v), 1)
    return dict(hover=r(hov), climb=r(clm), nose100=r(n1), nose70=r(n7), hover_nose100=r(hov+n1), hover_nose70=r(hov+n7), climb_nose70=r(clm+n7), climb_nose100=r(clm+n1), hover_nose70_low=r((hov+n7)*22.2/19.8), climb_nose70_low=r((clm+n7)*22.2/19.8), hover_nose100_low=r((hov+n1)*22.2/19.8), lift80_nose100=r(137-34.9+n1), all100=r(210-34.9+n1), wing_hover=r(hov/2), wing_climb=r(clm/2), xt90=[70, 150], xt60=[30, 60], pdb=[140, 264], battery=182)
def leg_area(p, cover):      # 다리 항력 넓이 m2 (항력계수 x 넓이, 추정). cover = 다리관에 물방울 모양 끼움 덮개
    q = p['hoop']; D, R, E = q['leg'][0]/1e3, q['rod'][0]/1e3, q['elbow']/1e3; a = 0
    for i in (0, 1): L = np.linalg.norm([q['foot'][i][0]-q['bar_x'][i], q['foot'][i][1]-q['bar_y'], q['foot'][i][2]-q['bar_z'][i]]); z = (q['bar_z'][i]-q['foot'][i][2])/L; l = (L-q['grip']-q['rod_out'])/1e3*z; a += 2*(1.1*D*l if not cover else .2*(D+.004)*l)+2*1.1*R*.05+2*.9*.028*.036+2*.5*E*.05
    a += 2*2*(q['bar_y']-q['grip']-98)/1e3*q['bar'][0]/1e3*(1.1 if not cover else .25); return a+2*.1*.2*.032      # 안장 덮개
def drag_area(p, S, fair):      # m2. 매끈한 코·등줄기·허브는 늘어난 젖은 넓이 0.056 m2 x 0.0060
    T = p['tail']; L = dict(wing=.012*S, vtail=.012*2*T['b']*(T['cr']+T['ct'])/2e6, motors=4*.8*.0556*.034, stopped_props=.003, booms_joints=.0015, fairings=.056*.006+2*.15*.035*.032, nose_inlet=.0005, legs=leg_area(p, fair))
    return L, 1.1*sum(L.values())
def run(p, M, S):
    W = M/1e3*9.81; o = dict(motor_fit=dict(Kt=round(KT, 4), KV_eff=round(KV), R=round(RE, 3), volt=22.), rows=[], drag={}); L = {}
    for fair in (True, False): L[fair] = drag_area(p, S, fair); o['drag']['다리 덮개 있음' if fair else '다리 덮개 없음'] = {**{k: round(v, 4) for k, v in L[fair][0].items()}, 'total_x1.1': round(L[fair][1], 4)}
    dr = lambda v, f: .5*1.225*v*v*L[f][1]+W*W/(.5*1.225*v*v*np.pi*4*.8)
    for prop in A:
        for kmh in (0, 70, 80, 90, 100):
            v = kmh/3.6; n, T, I = full(prop, v); r = dict(prop=prop, kmh=kmh, rpm=round(n), thrust_N=round(T, 1), amp_full=round(I, 1))
            if kmh:
                for f, k in ((True, 'fair'), (False, 'bare')): d = dr(v, f); r['drag_'+k] = round(d, 1); r['climb_'+k] = round((T-d)/W*v, 1); r['amp_level_'+k] = round(float(need(prop, v, d)), 1) if T > d else None
            o['rows'].append(r)
        for f, k in ((True, 'fair'), (False, 'bare')): vs = np.arange(50, 140, .5)/3.6; ok = [v for v in vs if full(prop, v)[1] > dr(v, f)]; o[f'vmax_{prop}_{k}'] = round(ok[-1]*3.6) if ok else None
    # 앞 모터 100 %, 뒤 0 일 때 날개 비틀림과 붐 자리 처짐 (껍질 G 0.9 GPa, 1.0 mm / 안쪽 스파 E 70 GPa, 가정)
    y = p['boom_y']; le, c, tc = G.at((110+y)/2); a, b = G.foil((110+y)/2, tc); Am = np.trapezoid(a-b, G.U)*c*c*.92/1e6; T = 4.644*9.81*(p['spar'][0]-p['xf'])/1e3; th = T*(y-110)/1e3*(2.1*c/1e3)/(4*Am**2*.9e9*1e-3); o['twist'] = dict(Nm=round(T, 1), wing_deg=round(np.degrees(th), 2), hover80_defl_mm=round(1.86*M/2e3*9.81*(y/1e3-.03)**3/(3*70e9*np.pi/64*(.02**4-.014**4))*1e3, 1)); return o
if __name__ == '__main__':
    import layout as X; p = X.P; print(json.dumps(run(p, 7150, G.ref()[0]/1e6), ensure_ascii=False, indent=0).replace('\n', ' ').replace('}, {', '},\n{'))
