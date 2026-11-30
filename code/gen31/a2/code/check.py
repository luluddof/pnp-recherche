# Independent brute-force checker (no SAT): does colouring contain red H or blue AP_b?
import itertools
def AP_edges(b):
    seq=[];lo,hi=0,b-1
    while lo<=hi:
        seq.append(lo)
        if lo!=hi: seq.append(hi)
        lo+=1;hi-=1
    return [(min(u,v),max(u,v)) for u,v in zip(seq,seq[1:])]
def MC_edges(a): return [(i,i+1) for i in range(a-1)]+[(0,a-1)]
def K_edges(a): return list(itertools.combinations(range(a),2))
def contains(col,n,edges,k,colour):
    # backtracking embedding search of ordered graph with k vertices
    adj={}
    for u,v in edges: adj.setdefault(v,[]).append(u)  # earlier neighbours of v
    f=[None]*k
    def rec(p,start):
        if p==k: return True
        for x in range(start,n-(k-1-p)):
            ok=all(col[(f[u],x)]==colour for u in adj.get(p,[]))
            if ok:
                f[p]=x
                if rec(p+1,x+1): return True
        return False
    return rec(0,0)
def valid(col,n,red,b):
    rk,a=red
    E=K_edges(a) if rk=='K' else MC_edges(a)
    if contains(col,n,E,a,1): return False,'red '+rk
    if contains(col,n,AP_edges(b),b,0): return False,'blue AP'
    return True,'ok'
