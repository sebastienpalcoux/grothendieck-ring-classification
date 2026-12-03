"""Finite-prefix tests at discriminants 53 and 56; the prefix (3,3,5) is omitted."""
from verify_quadratic_73_77 import F,isqrt,line_rows,possible


def profiles(prefix=(),left=4,mass=F(0)):
    if not left:
        if F(6,7)<=mass<=F(14,15):
            yield prefix
        return
    assert mass<F(6,7)
    for f in range(prefix[-1] if prefix else 3,1+int(left/(F(6,7)-mass))):
        new=prefix+(f,)
        if new not in ((3,3,3),(3,3,4),(3,3,5),(3,3,6)):
            yield from profiles(new,left-1,mass+F(1,f))


def check():
    for c,t0 in ((53,51),(56,30)):
        assert all(c*isqrt((t*t-4)//c)**2!=t*t-4 for t in range(3,t0))
        assert c*(t0-2)==49*(t0+2)
    data=list(profiles())
    output=set()
    for tup in data:
        if tup[:2]==(3,3) and all(f%3 for f in tup[2:]): continue
        s=1-sum(F(1,x) for x in tup)
        for Q,dims,r in line_rows(tup):
            for c in (53,56):
                if possible(s,Q,c,r):output.add((c,tup,s,Q,dims,r))
    assert output=={(53,(3,4,4,33),F(3,22),6,(1,1,2),F(i,9)) for i in (4,5)}
    s=F(3,22)
    even=[]
    for a in range(2,int(2/s)+1,2):
        if F(1,a)>=s: continue
        b=1/(s-F(1,a))
        if b.denominator==1 and b.numerator%2==0:even.append((a,int(b)))
    assert even==[(8,88)] and 2*F(49,53)*s*s>F(1,53)
    print(len(data),"finite-prefix profiles, two orientations, no realized frame.")
if __name__=="__main__":
    check()
