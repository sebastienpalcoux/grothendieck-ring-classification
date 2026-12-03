"""One-pair exclusion for discriminants 73, 76 and 77 without a height cutoff."""
from collections import Counter
from fractions import Fraction as F
from math import gcd,isqrt,lcm
from verify_quadratic_tenth import frame,triple_frames
def fraction_profiles(cap=F(2,17)):
    def visit(prefix,remaining,mass):
        if not remaining:
            if 1-cap<=mass<=F(14,15):yield prefix
            return
        assert mass<1-cap
        for f in range(prefix[-1] if prefix else 3,1+int(remaining/(1-cap-mass))):
            new=prefix+(f,)
            if new in ((3,3,3),(3,3,4),(3,3,6)):continue
            yield from visit(new,remaining-1,mass+F(1,f))
    return list(visit((),4,F(0)))
def line_rows(tup):
    freq=Counter(tup)
    if max(freq.values())==3:
        (f,m),(g,n)=freq.most_common()
        assert (m,n)==(3,1) and f in (4,5)
        rows=triple_frames(f,g)
    else:
        assert max(freq.values())<=2
        _,rows=frame.search(tup)
    s=1-sum(F(1,d) for d in tup)
    out=set()
    for _,(h,v,r) in rows:
        Q=frame.dot(v,v);step=s*Q
        if (step.numerator*r).denominator!=1:continue
        dims=tuple(sorted(int(x) for x,y in zip(h,v) if not y))
        if dims.count(1)==3:continue
        out.add((Q,dims,r))
    return out
def possible(s,Q,c,r):
    A,B=1/s**2,4/(s*Q)
    L=lcm(A.denominator,B.denominator);aa=int(L*A);bb=int(L*B);cc=c*L
    step=s*Q;p,q=step.numerator,step.denominator
    num=r*p
    if num.denominator!=1:return False
    residue=int(num)*pow(q,-1,p)%p
    if c>A:
        cap=isqrt(int(B/(c-A)))
        return any((k-residue)%p==0 and cc*isqrt((aa*k*k+bb)//cc)**2==aa*k*k+bb
                   for k in range(1,cap+1))
    for mod in (*range(2,100),128,225,243,256,343,625,961,1024,2401):
        squares={cc*i*i%mod for i in range(mod)}
        g=gcd(mod,p)
        if all((aa*k*k+bb)%mod not in squares for k in range(residue%g,mod,g)):
            return False
    return True
def low77():
    from pathlib import Path
    import json
    data=json.loads((Path(__file__).resolve().parents[1]/"rank6_atlas_crosswalk.json").read_text())
    for item in data["modeled"]+data["unresolved"]:
        N=item["N"]
        C=[[sum(m[i][k]*m[j][k] for m in N for k in range(6))
            for j in range(6)] for i in range(6)]
        C2=[[sum(C[i][k]*C[k][j] for k in range(6)) for j in range(6)] for i in range(6)]
        for d in range(1,16):
            P=[[C2[i][j]-11*d*C[i][j]+11*d*d*(i==j)
                for j in range(6)] for i in range(6)]
            assert frame.det(P)!=0
def check():
    cap=F(2,17);cases=[]
    for c in (73,76,77):
        max_trace=int(2*(c*cap**2+1)/(c*cap**2-1))
        cases.extend((c,t) for t in range(3,max_trace+1) if c*isqrt((t*t-4)//c)**2==t*t-4)
    assert cases==[(77,9)]
    low77()
    profiles=fraction_profiles();assert len(profiles)==81 and max(t[-1] for t in profiles)==63
    got=[]
    for tup in profiles:
        if tup[:2]==(3,3) and all(d%3 for d in tup[2:]):continue
        s=1-sum(F(1,d) for d in tup)
        for Q,dims,r in sorted(line_rows(tup)):
            for c in (73,76,77):
                if possible(s,Q,c,r):got.append((tup,c,Q,dims,r))
    assert got==[((3,4,4,12),73,3,(1,1,2),0)]
    assert all(73*isqrt((t*t-4)//73)**2!=t*t-4 for t in range(3,401))
    assert 2*F(398,402)/144>F(1,73)
    print("81 profiles; only the (3,4,4,12) conductor-73 line survives the arithmetic.")
if __name__=='__main__':check()
