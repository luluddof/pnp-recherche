from rmax import *; from flatlp import best
P=parse('12|34|56'); R=rmax(P,6); print(len(R),[fmt(q) for q in R])
print(best(R,grid=6))
