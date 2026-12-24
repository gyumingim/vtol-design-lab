import pin, sys, time; from sim import *
P, C, a = nominal(gains()); np.set_printoptions(precision=2, suppress=True, linewidth=220); print('Vs', C.Vs*3.6, 'th0', np.degrees(C.th0)); t0 = time.time()
def show(n, r, c=(0, 1, 2, 3, 7, 8, 9, 13, 14, 15, 16, 19, 23, 24, 25), m=14):
    y, S, TD, L = r; print('==', n, 'lost', S[0], 'T', S[1], 'tilt', S[2], 'pos', S[3], 'alt', S[4], 'sat', S[9], 'time', round(time.time()-t0, 1)); i = np.linspace(0, len(L)-1, m).astype(int); print(' '.join(f'{LOGC[q]:>7}' for q in c)); [print(' '.join(f'{v:7.2f}' for v in L[j][list(c)])) for j in i]; return L
if __name__ == '__main__':
    show('hover', fly(P, C, T=10, every=8)); show('pos step 3', fly(P, C, T=10, every=8, target=(3., 0.))); show('wind 5 side', fly(P, C, T=15, wind=(0, 5, 0, 0), every=8)); show('land', fly(P, C, T=30, h=3., prog=(0, 2, -1, 2, 1, 1), every=8)); show('cruise', fly(P, C, 'cruise', h=60, T=20, prog=(2, -1, -1, 2, 1, 0), every=8)); show('mission', fly(P, C, h=30, T=90, prog=(0, 3, 15, 3, 1, 1), every=8), m=40)
