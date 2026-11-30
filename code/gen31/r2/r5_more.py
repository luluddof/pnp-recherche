import re
exec(open('r5_meixner.py').read().split('tests={')[0])
def data(a):
    t=open('dl/%s.txt'%a).read()
    s=''.join(re.findall(r'%[STU] '+a+r' (\S+)',t))
    return [int(v) for v in s.split(',') if v]
par={'A305404':(3,fmpq(1,2),1,False),'A354242':(5,fmpq(1,2),1,False),'A354253':(9,fmpq(1,2),1,False),
'A346983':(5,fmpq(1,4),1,False),'A346984':(6,fmpq(1,5),1,False),'A346985':(7,fmpq(1,6),1,False),'A365556':(7,fmpq(2,3),1,False),
'A365557':(7,fmpq(5,6),1,False),'A365782':(3,fmpq(1,4),2,False),'A365794':(3,fmpq(3,4),2,False),'A365777':(2,fmpq(3,4),2,True)}
for a,(A,b,s,sh) in par.items():
    d=data(a); m=case(A,b,s,sh); th=sfrac(alph(A,b,s,sh))
    print(a, m==th, [int(v) for v in m[:len(d)]]==d, len(d))
