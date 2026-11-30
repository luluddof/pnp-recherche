from rmax import *; from flatlp import best
P=parse('12|34|56'); R=rmax(P,6)
R2=[q for q in R if all(len(K)>1 for K in q)]
print(len(R2),[fmt(q) for q in R2])
print(best(R2,grid=6))
