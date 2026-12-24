import pin; from tests import *
r=json.load(open('results/raw_F4.json',encoding='utf8'));rng=np.random.default_rng(SEED)
for i in range(6):
    j=mission(i,rng,(0.,.32)[i%2]); S=np.array(one(j)['S']); print(i, np.abs(S[:39]-np.array(r[i]['S'])[:39]).max(), S[40:44].round(1))
