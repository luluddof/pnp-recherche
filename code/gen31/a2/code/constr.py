# constructions as colourings: col[(i,j)] 1=red 0=blue
import itertools
ADJ={('A','B'),('B','C'),('C','D'),('D','E'),('E','A')}
def word3(b):
    t=b//2; eps=2 if b%2 else 1
    return 'CD'*(t-1)+'C'*eps+'E'*(t+eps-1)+'AB'*(t-1)
def col_from_word(w):
    n=len(w); col={}
    for i,j in itertools.combinations(range(n),2):
        p,q=w[i],w[j]
        blue = p==q or (p,q) in ADJ or (q,p) in ADJ
        col[(i,j)]=0 if blue else 1
    return col,n
def insert_blocks(w,positions,size):
    # labels: blocks get unique labels 'X0','X1',...; returns list of labels
    lab=list(w); off=0
    for k,p in enumerate(sorted(positions)):
        lab[p+off:p+off]=['X%d'%k]*size; off+=size
    return lab
def col_from_labels(lab):
    n=len(lab); col={}
    for i,j in itertools.combinations(range(n),2):
        p,q=lab[i],lab[j]
        if p.startswith('X') or q.startswith('X'): col[(i,j)]=0 if p==q else 1
        else:
            blue = p==q or (p,q) in ADJ or (q,p) in ADJ
            col[(i,j)]=0 if blue else 1
    return col,n
