# r*_Z s table for r,s<=17 from Lynn 1810.05163 App. A (Lit; starred = upper bound only; 10*17,11*17 starred)
rows="""1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17
2 4 4 6 6 8 8 10 10 12 12 14 14 16 16 18
4 4 7 8 8 8 11 12 12 12 15 16 16 16 19
4 8 8 8 8 12 12 12 12 16 16 16 16 20
8 8 8 8 13 14 15 16 16 16 16 16 21
8 8 8 14 14 16 16 16 16 16 16 22
8 8 15 16 16 16 16 16 16 16 23
8 16 16 16 16 16 16 16 16 24
16 16 16 16 16 16 16 16 25
16 26 26 27 27 28 28 29
26 26 28 28 30 30 32
26 28 30 32 32 32
28 32 32 32 32
32 32 32 32
32 32 32
32 32
32"""
Z={}
for r,line in enumerate(rows.split('\n'),1):
    vals=list(map(int,line.split()))
    for k,v in enumerate(vals):
        s=r+k; Z[r,s]=v; Z[s,r]=v
STAR={(10,17),(17,10),(11,17),(17,11)}
def z(r,s):
    if r==0 or s==0: return 0
    return Z[r,s]
