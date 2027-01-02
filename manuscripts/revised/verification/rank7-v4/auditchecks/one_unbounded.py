"""Recompute the unbounded reduction, including every symbolic record.
Use complementary 4 by 4 determinants, primitive integer exterior
coordinates and their contractions. Eigenspace signs come from the star
matrix, without choosing a basis for the two unknown directions.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from one_arithmetic import *
from itertools import combinations
import last_divisors as alt
import tail
def local(c,fs,fac,j,C,p):
    f=max(val(g,p) for g in fs)
    v=val(C,p)
    k0=max(f,2)
    # Recheck two further representatives of each parity. For v_p(k)
    # above k0, map the result back to the first exponent of that parity.
    found=set()
    for e in range(v,k0+7,2):
        if p==5 and 5 in fs and e>1:continue
        d=max(f,e)
        if p==2:
            cap=max(z//2 for i,m,x,z in two_data(c,j))
            # Increase the unit modulus by one bit.
            units=range(1,2**(cap+2),8)
        else:
            if j and period(c,p,d)%2==0:continue
            units=sorted(set(x*x%p for x in range(1,p)))
        for u in units:
            k=(C//p**v)*u*p**e
            s=reciprocal(fs)-Q(1,k)
            if not s:continue
            a=d+val(s.numerator,p)-val(s.denominator,p)
            assert a>=0
            if a>(cap if p==2 else 0):continue
            if not possible(c,fac+((1,1,k),),p,s):continue
            if p!=2:return {True}
            for i,m,minus,plus in two_data(c,j):
                if i<2 and minus<d or plus<2*a:continue
                w=plus+2*(d-a)
                if w<val(c,2):continue
                if e>k0+2:
                    e0=k0+1+((e-k0-1)%2)
                    assert (e0,w-2*(e-e0)) in found
                else:found.add((e,w))
    return found
def symbolic():
    allrows=set()
    for c in range(5,30):
        if not fundamental_d(c):continue
        for fs in prefix(c):
            s0=reciprocal(fs)
            s=s0-Q(1,3000)
            if c*(s*s-Q(4,3000**2))>1:continue
            l,h=interval(c,fs,s,s0,s/(3000**2*s*s-2),7)
            if l>h:continue
            for fac in families(c,fs):
                for j in (0,1):
                    C=cls(c,fac,j)
                    P={p for f in fs+(C,) for p,v in prime(f)}
                    if not all(local(c,fs,fac,j,C,p) for p in sorted(P-{2})):continue
                    for e,w in local(c,fs,fac,j,C,2):
                        allrows.add((c,fs,fac,j,C,e,w))
    target=set(orig.symbolic())
    print('Recomputed symbolic records',len(allrows),Counter(c for c,*_ in allrows))
    assert allrows==target and len(target)==311,(len(target-allrows),len(allrows-target),list(allrows-target)[:1],list(target-allrows)[:1])
    return sorted(allrows)
@cache
def exterior(U):
    assert len(U)==4
    val3={}
    for key in combinations(I,3):
        sub=[tuple(row[i] for i in I if i not in key) for row in U]
        val3[key]=(-1)**sum(key)*pe.det(sub)
    g=gcd(*val3.values())
    assert g
    omega={k:v//g for k,v in val3.items()}
    def entry(i,j,k):
        if len({i,j,k})<3:return 0
        return omega[tuple(sorted((i,j,k)))]*(-1)**((i>j)+(i>k)+(j>k))
    N=sum(x*x for x in omega.values())
    R=[tuple(entry(i,j,k) for j,k in combinations(I,2)) for i in I]
    G=tuple(tuple(dot(a,b) for b in R) for a in R)
    assert all(not dot(row,r) for row in U for r in G)
    for i in I:
        for j in I:
            assert dot(G[i],G[j])==N*G[i][j]
    C=tuple(tuple(sum(entry(i,j,z)**2 for z in I) for j in I) for i in I)
    assert all(C[i][j]*N==G[i][i]*G[j][j]-G[i][j]**2 for i,j in product(I,repeat=2))
    return N,G,C
def partial_signs(c,sp,U):
    N,G,C=exterior(U)
    s0=Q(G[0][0],N)
    s=s0-Q(1,3000)
    assert s>Q(1,6)
    odd=[u for u,r in zip(U,parity(sp)) if r<0]
    init=[]
    for i in I:
        star=[int(i==j)-sum(Q(2*u[i]*u[j],dot(u,u)) for u in odd) for j in I]
        if max(map(abs,star))!=1:return
        if not C[i][0] and (not G[i][0] or G[i][0]%G[0][0]):return
        if not star[i]:init.append((0,))
        elif not C[i][0] and abs(G[i][0])==G[0][0]:
            init.append((G[i][0]//G[0][0],))
        else:init.append((-1,1))
    fs=tuple(f for f,d in sp for _ in range(1+bool(d)))
    p=s/(3000**2*s*s-2)
    lo,hi=interval(c,fs,s,s0,p,sum(t!=(0,) for t in init))
    if (5,5) in sp and not any(f!=5 and d==5 for f,d in sp):lo=max(lo,2*s-Q(3,5))
    if hi<lo:return
    for z in product(*init):
        a=[]
        r=0
        for f,d in sp:
            x=dot(z,U[r])
            if f%2:
                if x!=1+bool(d) or d and dot(z,U[r+1]):break
            elif x%2:break
            a.append(x)
            r+=1+bool(d)
        else:
            R=Q(dot(z,[dot(y,z) for y in G]),N)
            B=1-sum(Q(2*b*b,f*f*(1+bool(d))) for b,(f,d) in zip(a,sp))
            q=1-sum(Q(b,f) for b,(f,d) in zip(a,sp))
            err=sqrtplus(R/3000)
            if q+err<lo or q-err>hi:continue
            if B<max(0,abs(q)-err)**2:continue
            yield tuple(a)
def permitted(rec,b):
    c,fs,fac,j,C,e,w=rec
    if c!=5 or any(r>1 and f%2==0 for r,d,f in fac):return True
    v=[(f,y) for (r,d,f),y in zip(fac,b) if f%4==2]
    if len(v)+(e==1)!=2:return True
    if e==1:return v[0][0]>10
    return sum(Q(y-1,f) for f,y in v)==0
def limits(U):
    N,G,C=exterior(U)
    u=G[0][0]
    S=Q(u,N)
    a,b=S.numerator,S.denominator
    assert S>Q(1,6)+Q(1,3000)
    p=[abs(v) for v in G[0]]
    good=[i for i in range(1,7) if 50*p[i]>N and C[0][i] and
          all(not q or 3000*abs(q)>4*N for q in (p[i]-u,p[i]-2*u))]
    bounds=[]
    for J in combinations(good,4):
        R=lcm(*(prod(C[i][j] for j in J if i!=j) for i in J))
        if not R:continue
        num=(R*N)**2*(50*u)**4
        den=prod(50*p[i]-N for i in J)
        M=(num+den-1)//den
        assert 3000*M>=10**6*N
        bounds.append(M*b**4*(M+4)**2)
    assert bounds
    return min(bounds)
@cache
def assess(c,sp):
    actual=old.frames(sp)
    ours=generate(sp)
    check={key(sp,flatten(sp,r)) for r in actual}
    assert set(ours)==check
    signs={k:set(partial_signs(c,sp,U)) for k,U in ours.items()}
    for fr in actual:
        A=flatten(sp,fr)
        name=key(sp,A)
        assert signs[name]==set(tail.signs(c,sp,fr))
    return actual,signs
def queue():
    records=symbolic()
    sizes={}
    keep=set()
    cases=[]
    count=Counter()
    degree=Counter()
    for rec in records:
        c,fs,fac,j,C,e,w=rec
        if fs==(4,7,7,7) or any(a==3 for a,d,f in fac):
            if fs==(4,7,7,7):
                assert val(C,7)%2==int(fac[1][0]==3)
            else:
                assert fs==(5,7,7,7) and c==5
                s0=reciprocal(fs)
                s=s0-Q(1,3000)
                assert s0-sqrtplus(Q(7,3000))>interval(c,fs,s,s0,s/(3000**2*s*s-2),7)[1]
            continue
        sp=old.specof(fac)
        actual,options=assess(c,sp)
        sizes[c,sp]=len(actual)
        caps=[]
        for fr in actual:
            U=flatten(sp,fr)
            name=key(sp,U)
            if not any(permitted(rec,b) for b in options[name]):continue
            h=limits(U)
            assert h==tail.height(fr)
            keep.add((c,sp,fr))
            caps.append(h)
        if not caps:continue
        count['frames']+=len(caps)
        count['records']+=1
        bound=max(caps)
        a,b=reciprocal(fs).as_integer_ratio()
        if not j:
            # H_* = 4 would require (T_(n/2)+2)=2s0*k.
            assert all(not sw.issquare(2*a*b*C*d) for d in [1,basic(c)])
        n=1 if j else 2
        while True:
            T=sw.TC(c,n)[0]
            if T+2>bound:break
            degree[c]=max(degree[c],n)
            if (T+2)*b*b>=(3000*a-b)**2 and all(not (T-2)%f for f in fs+(C,)):
                cases.append((rec,n))
            n+=2
    count['initial']=sum(sizes.values())
    count['unique']=len(keep)
    print('Symbolic: independent blocks, signs and complementary minors',dict(count),'max n',dict(degree))
    assert (count['initial'],count['records'],count['frames'],count['unique'])==(1472,45,144,60)
    assert degree=={5:218,8:86}
    assert sorted(cases)==sorted(tail.search()[2]) and len(cases)==795
    return cases
def certify():
    data=json.loads((sw.BASE/'checks'/'traces.json').read_text())
    # Pocklington using *all* listed factors of p-1. Check that this
    # is a finite DAG and that all stored factorizations are complete.
    known={2}
    for p,g,L in data['proofs']:
        assert p>2 and 1<g<p and p not in known
        assert set(L)<=known and prod(L)==p-1
        assert pow(g,p-1,p)==1
        for q in set(L):assert gcd(p,pow(g,(p-1)//q,p)-1)==1
        known.add(p)
    cover=set()
    for c,n,fs in data['traces']:
        assert (c,n) not in cover and set(fs)<=known
        cover.add((c,n))
        M=trace(least(c),n)
        assert prod(fs)**2*(basic(c) if n%2 else 1)==M+2
    print('Archive trace primes independently rechecked',len(known)-1,'entries for',len(cover),'different traces')
    assert len(known)==277
    return cover
if __name__=='__main__':
    q=queue()
    assert certify()=={(t[0],n) for t,n in q}
    alt.verify(q)
