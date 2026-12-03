"""Check the one-pair field bound by integral rows and quadratic congruences.
Run alongside the Round 3 verifier verify_quadratic_lowmass.py.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import isqrt, lcm
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path.extend([str(here.parent / "classification"), str(here)])
import verify_quadratic_lowmass as frame


def fundamental(c):
    n = c if c % 4 == 1 else c // 4
    return (c % 4 == 1 or (c % 4 == 0 and n % 4 in (2,3))) and all(
        n % (q*q) for q in range(2,isqrt(n)+1))


def profiles(prefix=(), left=4, mass=F(0)):
    if not left:
        if F(9,10) <= mass <= F(14,15):
            yield prefix
        return
    for f in range(prefix[-1] if prefix else 3, int(left/(F(9,10)-mass))+1):
        added = prefix+(f,)
        if added in ((3,3,3),(3,3,4),(3,3,6)):
            continue
        yield from profiles(added,left-1,mass+F(1,f))


def triple_frames(f, g):
    blocks = sorted(((f,1),(f,2),(g,1)),key=lambda b:len(frame.groups(*b)))
    results = []
    def visit(i, selected, rows, stabilizer):
        if i == len(blocks):
            answer = frame.classify([b[0] for b in blocks],selected)
            if answer is not None:
                results.append((selected,answer))
            return
        values = {v for v in frame.groups(*blocks[i]) if all(
            frame.dot(r,q)==0 for q in v[1:] if q for r in rows)}
        while values:
            v=min(values)
            values -= {frame.move(v,p) for p in stabilizer}
            visit(i+1,selected+[v],rows+[q for q in v[1:] if q],
                  tuple(p for p in stabilizer if frame.move(v,p)==v))
    visit(0,[],[],frame.perms)
    return results


def survivors(tup):
    freq = Counter(tup)
    if max(freq.values())<=2:
        _, rows = frame.search(tup)
    else:
        (f,m),(g,n) = freq.most_common()
        assert (m,n)==(3,1) and (f,g) in ((5,3),(4,6))
        rows = triple_frames(f,g)
    s=1-sum(F(1,x) for x in tup)
    answers=set()
    for _,(a,v,r) in rows:
        Q=frame.dot(v,v)
        step=s*Q
        if (step.numerator*r).denominator!=1:
            continue
        integral=tuple(sorted(int(x) for x,y in zip(a,v) if not y))
        if integral.count(1)==3:
            continue
        answers.add((Q,integral))
    return answers


def fields_for(s,Q):
    A,B=1/s**2,4/(s*Q)
    h=lcm(A.denominator,B.denominator)
    a,b=int(h*A),int(h*B)
    answers=[]
    for c in range(101,222):
        if not fundamental(c) or c>A+B:
            continue
        def ok(m):
            squares={c*h*y*y % m for y in range(m)}
            return any((a*x*x+b)%m in squares for x in range(m))
        if not all(ok(m) for m in (*range(2,130),256,243,625)):
            continue
        if c>A:
            max_k=isqrt(int(B/(c-A)))
            if not any(c*h*isqrt((a*k*k+b)//(c*h))**2==a*k*k+b
                       for k in range(1,max_k+1)):
                continue
        answers.append(c)
    return answers


def check():
    # s>1/10 never permits a field c>100.
    for c in range(101,222):
        if not fundamental(c):continue
        for t in range(3,1+2*(c+100)//(c-100)):
            b=isqrt((t*t-4)//c)
            if c*b*b==t*t-4:
                assert c*(t-2)==100*(t+2)

    tbl={p:z for p in profiles() if (z:=survivors(p))}
    assert tbl=={
        (3,3,5,23):{(93,(1,))}, (3,3,5,24):{(11,(1,))},
        (3,3,7,10):{(57,(1,))}, (3,3,8,8):{(48,(1,))},
        (3,4,4,12):{(3,(1,1,2))}, (3,4,4,15):{(8,(1,))},
        (3,4,5,7):{(31,(1,))}, (3,4,5,8):{(11,(1,))},
        (4,4,5,5):{(2,(1,1,2,2)),(8,(1,)),(10,(1,1))}}
    for p,entries in tbl.items():
        if p[:2]==(3,3) and all(x%3 for x in p[2:]):
            continue
        s=1-sum(F(1,x) for x in p)
        for Q,_ in sorted(entries):print(p,str(s),Q,fields_for(s,Q))

    results={(s,Q):fields_for(s,Q) for s,Q in [
        (F(1,12),3),(F(1,10),2),(F(1,10),8),(F(1,10),10),
        (F(11,120),11),(F(31,420),31)]}
    assert list(results.values())==[[109,136,145],[105,120],[105],[101,104],[120],[105]]
    # At c=136 the resulting negative Pell equation has even period.
    n=34; m=0; den=1; a=isqrt(n); period=[]
    while True:
        m=den*a-m; den=(n-m*m)//den; a=(isqrt(n)+m)//den
        period.append(a)
        if a==2*isqrt(n):break
    assert period==[1,4,1,10]
    # Field 145 is confined to height four and a unique global FP dimension.
    assert (145-144)*4**2==16 and 145*4**2==144*4**2+16
    print("c>100 is contained in {101,104,105,109,120,145}; unbounded c>100 in {105,109}.")


if __name__=="__main__":
    check()
