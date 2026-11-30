# red monotone cycle MC_a detection via DP over path-length sets (bitmask)
def has_red_MC(n,red,a):
    # S[s][t]: bitmask of k such that red monotone path s=..=t with k vertices (k>=2)
    S=[[0]*n for _ in range(n)]
    for s in range(n):
        for t in range(s+1,n):
            m=0
            if red(s,t): m|=1<<2
            for u in range(s+1,t):
                if S[s][u] and red(u,t): m|=S[s][u]<<1
            S[s][t]=m
            if a>=3 and red(s,t) and (m>>a)&1: return True
    return False
