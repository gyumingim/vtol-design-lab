import numpy as np
def twall(g):      # 겉면마다 실제 껍질 두께: 층과 나란한 면 = 위·아래 껍질 (07 0.4, 08 = N8 겹 x 0.2), 나머지 = 벽 5줄 2.2. 12-25: 전에는 2.5 로 한꺼번에 둬서 얇은 껍질 밑 성긴 채움을 꽉 찬 PLA 로 읽었음
    n8 = int(__import__('os').environ.get('N8', 11))*.2; c8 = (np.abs(g.P[:, 1]) > 60) if np.ptp(g.X[:, 1]) > 150 else np.ones(len(g.P), bool); return np.where(c8, np.where(np.abs(g.N[:, 0]) > .9, n8, 2.2), np.where(np.abs(g.N[:, 2]) > .9, .4, 2.2))
