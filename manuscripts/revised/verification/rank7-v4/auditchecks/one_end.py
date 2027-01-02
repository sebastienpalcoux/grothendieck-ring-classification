"""Separate quotient, height, fusion and sign tests for §§16.4, 16.7.
Use the independently checked frame sets of one_frames. No cutoff on a
unit index. The squared minor is tested in signed norm, not d_i^2 | D.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from one_frames import *
from fractions import Fraction as Q
from functools import cache
import json
@cache
def least(c):
    # u=x+y*(q+sqrt(c))/2.  Then 0<x/y-(sqrt(c)-q)/2
    # =1/(y^2*(x/y+(sqrt(c)+q)/2)) < 1/(2*y^2).
    # Thus x/y is a continued-fraction convergent; no index-three fixup.
    q=c%2
    p,d=-q,2
    h,j,k,l=1,0,0,1
    while True:
        a=(isqrt(c)+p)//d
        h,j,k,l=a*h+j,h,a*k+l,k
        if (2*h+q*k)**2-c*k*k==4:
            assert 2*h+q*k==qs.unit(c)
            return 2*h+q*k
        p=a*d-p
        d,m=divmod(c-p*p,d)
        assert d>0 and not m
@cache
def index(c,T):
    x=least(c)
    i=1
    a,b=2,x
    while b<T:a,b=b,x*b-a;i+=1
    return i if b==T else None
def candidates(H,V,s):
    B=dot(V,V)
    D=Q(B,s)
    if D%1:return ()
    # Wedge integrality against the primitive direction is equivalent
    # to existence of an integral intercept.
    if any((x*v-y*u)%1 for x,u in zip(H,V) for y,v in zip(H,V)):return ()
    best=[(sum((a*w-b*v)**2 for b,w in zip(H,V)),i)
          for i,(a,v) in enumerate(zip(H,V)) if a*v]
    if not best:return None
    G,i=min(best)
    assert G.denominator==1 and G<=D
    a,u=H[i],V[i]
    # With m=N(d_i), use B*m = B*a^2+a*u*Delta*j-u^2/s.
    r=B*a*a-u*u/s
    J=set()
    for g in sw.divs(int(G)):
        for h in sw.divs(int(G)):
            for m in (-g*h,g*h):
                j=(B*m-r)/(a*u*D)
                if j>0 and not j%1:J.add(int(j))
    return tuple(sorted(J))
def check(H,V,s,j,F):
    B=dot(V,V)
    t=j/s
    T=2+B*j*j/s
    if T%1 or sw.issquare(int(T*T-4)):return
    # Work in a generic quadratic algebra with radical t^2+4/(sB).
    A=pe.Ring(t*t+4/(s*B))
    u=[(a+t*b/2,Q(b,2)) for a,b in zip(H,V)]
    D=A.unit(u)
    def integral(x):return not ((2*x[0])%1 or A.norm(x)%1)
    if not integral(D):return
    for f in set(F):
        if (T-2)%f or not integral((Q(D[0],f),Q(D[1],f))):return
    for x,y in u:
        if not integral((x,y)) or not A.norm((x,y)):return
        if x<1 and A.d*y*y<(1-x)**2:return
        if not integral(A.mul(D,A.inv((x,y)))):return
    return int(T)
def star_table(c,sp,fr,H,V,s,j):
    p,tau=pe.layer(c,V,H,s,j/s)
    z=Counter(tau)
    static=[]
    r=0
    for f,d in sp:
        a=fr[r]
        if d:
            b=fr[r+1]
            p,t=pe.Ring(fundamental(d)).layer([(Q(x,2),Q(y,2)) for x,y in zip(a,b)],(f,0))
            z.update(t)
            static.append((2,f,a,b))
            r+=2
        else:
            for i,l,k in pe.TRI:z[i,l,k]+=Q(a[i]*a[l]*a[k],f)
            static.append((1,f,a,(0,)*7))
            r+=1
    if any(x<0 or x%1 for x in z.values()):return
    return z,static
def valid(c,fs,H,V,s,j,T,du,Z,static):
    L=s*s+sum(Q(2,f*f) for f in fs)
    lo=max(3*L-1-s,2*s-1,Q(1,7)-2*s,4*s-3+2*(1-s)**2/(1-L))
    for nu in pe.signs(du,V,H,static,Z,False):
        q=s*dot(nu,H)
        if q<lo:continue
        t=2*dot(nu,V)*s/(j*dot(V,V))
        if c%2:
            a=1 if c%8==5 else -1
            modes=[(0,1),(2*a,2),(4*a,3)]
        else:
            modes=[(i,2) for i in (-2,0,2)]
        # Exact mode tests imply the coarser upper intervals. We omit
        # all rounded upper bounds to make this test strictly easier.
        if all(c*(T-2)*(b*s+q-t)**2<=C*C*(T+2) for b,C in modes):
            yield nu
@cache
def targets():
    return json.loads((sw.BASE/'baseline'/'realized_rings.json').read_text())['rings']
def tensor(du,Z):
    def N(i,j,k):
        if i==0:return int(j==k)
        if j==0:return int(i==k)
        if k==0:return int(i==du[j])
        return int(Z[tuple(sorted((i,j,du[k])))])
    R=[[[N(i,j,k) for k in I] for j in I] for i in I]
    for i,j,k,l in product(I,repeat=4):
        assert sum(R[i][j][p]*R[p][k][l] for p in I)==sum(R[j][k][p]*R[i][p][l] for p in I)
    return R
def number(R):
    profile=lambda U:sorted(sorted(y for w in h for y in w) for h in U)
    L=profile(R)
    for t in targets():
        if profile(t['N'])!=L:continue
        for v in permutations(range(1,7)):
            p=(0,)+v
            if all(R[i][j][k]==t['N'][p[i]][p[j]][p[k]] for i,j,k in product(I,repeat=3)):
                return (t['number'],p)
def run(extra=()):
    for c in range(5,780):
        if qs.fundamental(c):least(c)
    counts=Counter()
    def broad():
        for c,fs,fac,e,h in sorted(extra):
            assert all(j<3 for j,d,f in fac)
            yield 'single',old.specof(fac),(c,e)
    for tag,sp,rule,oriented in validate(broad() if extra else specs()):
        fs=tuple(f for f,d in sp for _ in range(1+bool(d)))
        for A,H,V,s,du in oriented.values():
            B=dot(V,V)
            if tag=='repeated':
                if B not in rule:continue
                rules=rule[B]
            else:rules=[rule]
            counts[tag,'inputs']+=1
            js=candidates(H,V,s)
            assert js==one.content(H,V,s)
            if js is None:
                counts[tag,'near-group']+=1
                assert fs==(6,)*5 and H.count(1)==6
                continue
            for j in js:
                counts[tag,'trials']+=1
                T=check(H,V,s,j,fs)
                assert bool(T)==one.tests(H,V,s,j,fs)
                if not T:continue
                counts[tag,'quotients']+=1
                for c,e in rules:
                    # Actual trace conditions and field membership suffice
                    # here. Verify the archived arithmetic progression includes n.
                    n=index(c,T)
                    if n is None or n%2!=e:continue
                    if c*s**2*(T-2)>T+2:continue
                    if ((T+2)/s**2)%c:continue
                    assert any(n>=i and not (n-i)%d for i,d,w in qs.starts(c,fs,e))
                    counts[tag,'height']+=1
                    result=star_table(c,sp,A,H,V,s,j)
                    if not result:continue
                    Z,static=result
                    R=tensor(du,Z)
                    signs=list(valid(c,fs,H,V,s,j,T,du,Z,static))
                    counts[tag,'tables']+=1
                    if extra: print('Extra table',c,fs,n,j,'sign count',len(signs))
                    if signs:
                        counts[tag,'with signs']+=1
                        counts[tag,'signs']+=len(signs)
                        target=number(R)
                        print('Table',tag,c,fs,n,j,'signs',signs,'match',target)
                        if target:
                            assert target[0]==(31 if tag=="repeated" else 21)
                        elif c==5:
                            from twins import match_actual
                            match_actual(R,fs)
                        else:
                            assert c==12
                            from twins import rational12
                            rational12(static,signs,s)
    print('Quotients and products by canonical orientation',dict(counts))
    if extra:
        assert counts['single','tables']==4 and not counts['single','with signs']
        return
    assert [counts['single',k] for k in ('trials','quotients','height','tables','with signs','signs')]==[307,79,79,9,4,5]
    assert [counts['repeated',k] for k in ('quotients','height','tables','with signs')]==[398,326,2,2]
if __name__=='__main__':
    run()
    import twins
    twins.extra()
