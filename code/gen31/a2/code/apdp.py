# longest blue alternating path (AP pattern, starting at leftmost vertex) via DP; colour col[(i,j)] 1=red 0=blue
def longest_ap(n,blue):
    # blue(i,j) callable for i<j
    FR=[[0]*n for _ in range(n)]; FL=[[0]*n for _ in range(n)]
    best=1 if n else 0
    for d in range(n-1,0,-1):
        for l in range(0,n-d):
            r=l+d
            if not blue(l,r): continue
            # FR: last at r; previous state (l, r', L) with r'>r
            m=2
            for r2 in range(r+1,n):
                if FL[l][r2]: m=max(m,FL[l][r2]+1)
            FR[l][r]=m
            m=0
            for l2 in range(0,l):
                if FR[l2][r]: m=max(m,FR[l2][r]+1)
            FL[l][r]=m
            best=max(best,FR[l][r],FL[l][r])
    return best
