"""Complete bounded supplementary lengths with quadratic intrinsic dimension.
Use the grouped powers and the trace identity in the manuscript.
"""
from collections import defaultdict
from quarticboundedbeta import *

# Successive small-prime tests. A tuple is (k,l,a,b) for the d,b,c fields,
# with z=k-l and w=k-2l. All three axes have integer exponents.
PRIMES={
    (5,8,40): (3,5,41,11,31,7,241,19,17,29,13,71,281,631,2521,1009,3361),
    (8,12,24): (3,5,11,7,97,241,73,19,17,29,13,41,71,337,673,3361,2521,1009,2017),
    (5,12,60): (3,5,11,61,7,241,19,181,17,13,41,71,29,421,2521,1009,3361),
    (5,24,120): (3,5,11,7,241,13,29,41,71,211,19,17,1009,2521,3361),
}


@cache
def fundamental(d):
    _,(n,x,y,v),*_ = quadratic_rays(d,10000,1)
    assert x*y%n==0 and v*v-d*(x*y//n)**2==4
    return v,x*y//n,n


@cache
def period(d,p):
    """Traces and signed coefficients of sqrt(d) through an entire period."""
    T,Y,n=fundamental(d)
    u,v=2,0
    x,y=[u],[v]
    t=T*pow(2,-1,p)%p;s=Y*pow(2,-1,p)%p
    while True:
        u,v=(t*u+d*s*v)%p,(t*v+s*u)%p
        if u==2 and v==0:break
        x.append(u);y.append(v)
    return tuple(x),tuple(y)


def ratio_masks(vals,p):
    out=[0]*(p+2)
    for i,v in enumerate(vals):
        a,b=v.numerator,v.denominator
        j=(8*a*pow(b,-1,p))%p if b%p else p
        out[j]|=1<<i
    out[p+1]=(1<<len(vals))-1
    return out


def power_masks(families,d):
    masks=[0]*d
    for i,P in enumerate(families):
        for a,m in P:
            j=gcd(d,m)
            for z in range(a%j,d,j):masks[z]|=1<<i
    return masks


def refine(states,field,values,families,moduli,p):
    d,b,c=field
    hd,hb,hc=moduli
    A,Y=period(d,p)
    B,H=period(b,p)
    C,Z=period(c,p)
    od,ob,oc=len(A),len(B),len(C)
    nd,nb,nc=lcm(hd,od),lcm(hb,ob),lcm(hc,oc)
    masks=power_masks(families,nd)
    ratios=ratio_masks(values,p)
    inv=[0]+[pow(i,-1,p) for i in range(1,p)]
    M=isqrt(d*b*c)%p
    assert (M*M-d*b*c)%p==0
    out=[]
    for k,l,u,v,t in states:
        for i in range(k,nd,hd):
            mask=masks[i]&t
            if not mask:continue
            for j in range(l,nd,hd):
                a=A[j%od];e=Y[j%od]
                den=inv[(a+A[(i-j)%od])%p]
                for x in range(u,nb,hb):
                    z=B[x%ob]
                    s=(z*a+4)%p
                    w=(4*(a+z))%p
                    h=(M*H[x%ob]*e)%p
                    for y in range(v,nc,hc):
                        m=y%oc
                        num=s*C[m]+w-h*Z[m]
                        q=ratios[num*den%p if den else (p if num%p else p+1)]
                        if mask&q:out.append((i,j,x,y,mask&q))
    return out,(nd,nb,nc)


def sieve(field,classes):
    ds=tuple(sorted(field))
    assert ds in PRIMES and len({fundamental(d)[2] for d in ds})==3
    states=[(0,0,0,0,(1<<len(classes))-1)]
    m=(1,1,1)
    values=list(classes)
    families=list(classes.values())
    for p in PRIMES[ds]:
        states,m=refine(states,field,values,families,m,p)
        if not states:break
    out=defaultdict(set)
    for k,l,a,b,s in states:
        while s:
            i=(s&-s).bit_length()-1
            s-=1<<i
            out[values[i]].add((k,(k-2*l)%m[0]))
    return m[0],out


def key(y):
    t=y.table
    d=t.r.d
    g=next((p.g for p in t.r.pairs if p.g!=d),d)
    if g==d:return
    return (d,*sorted((g,axis(d,g)))),Fr(y.S*y.S,t.T*y.H)


def reduce_data(data):
    pairs=defaultdict(lambda:defaultdict(set))
    for y in data:
        x=key(y)
        if x is not None:pairs[x[0]][x[1]].update(y.exponents)
    cuts={f:sieve(f,r) for f,r in pairs.items()}
    for k,v in cuts.items():
        print(k,len(pairs[k]),len(v[1]),sorted(v[1]),flush=True)
    c=0;rows=[]
    for y in data:
        x=key(y)
        if x is None:
            if completion(y):rows.append((y,None))
            continue
        g,k=x
        n,S=cuts[g]
        if k not in S:continue
        c+=1
        if not completion(y):continue
        z={(a,b) for a,b in S[k] if any(
            (a-k0)%gcd(n,m)==0 for k0,m in y.exponents)}
        if z:rows.append((y,(g,k,n,z)))
    print('Modular survivors at unequal axes, total after completion',c,len(rows),flush=True)
    return rows


def different(y,state):
    field,ratio,n,kw=state
    d,b,c=field
    t=y.table
    T=t.T
    h=Fr(y.H,T)
    s=Fr(y.S,T)
    assert n%8==0
    if d==5:
        assert (b,c)==(8,40)
        if h in (Fr(1,9),Fr(8,9)):
            assert n%36==0 and all(k%36==18 and (k+w)%36==0 for k,w in kw)
        else:
            assert h in (Fr(16,23),Fr(2,23))
            assert ratio<7 and n%5040==0
            assert all((k%5040,w%5040) in ((12,4),(5028,5036)) for k,w in kw)
        return
    if (d,b,c)==(8,5,40):
        if h==Fr(1,2):return
        if h in (Fr(1,5),Fr(4,5)):
            assert all(k%2 and (k+w)%8==0 for k,w in kw)
            return
        assert h in (Fr(4,9),Fr(5,9),1)
        assert all(k%2==0 for k,w in kw)
        if h==1:assert s==Fr(3,2) and 5*T==2*t.M and 5*t.Q==t.M
        return
    assert sorted(field)==[8,12,24]
    for k,w in kw:
        if d==8:
            if h==Fr(1,3):assert k%4==w%4==2
            elif h==Fr(1,2):assert k%4==2 and w%4==0
            else:assert h==Fr(8,17) and k%8==4 and w%8 in (0,2,6)
        elif h==Fr(1,2):
            assert k%4==2 and w%2==0
        else:
            assert h==Fr(2,7) and k%8==4 and w%8 in (0,2,6)


def same(y):
    t,S,H,D,progs=y
    (d,P,F),G,M,T,Q=t
    assert d in (8,12)
    if d==8 and Fr(H,T).denominator%2==0:return
    if d==12:
        assert P==(Pair(12,6,1,1,2,4),)*2
        assert (M,S,T,H,Q)==(4,2,2,1,0) and D[0].b==2
        return
    i=next(i for i,b in enumerate(G) if isinstance(b.p,Pair))
    p,m=G[i].p,G[i].m
    assert p==Pair(8,2,2,1,4,m)
    assert G[i].y==0
    if m==7:
        assert P==(p,p) and (M,S,T,Q)==(7,3,3,1) and H in (1,2)
        assert D[i].b==4 and G[i].c==6
        return
    assert P==(p,) and D[i].b==2 and D[i].c in (-4,0,4)
    b=sum(x.b for x,v in zip(D,G) if type(v.p)==int)
    if m==6:
        assert F==(8,8) and (M,S,T,H,Q)==(24,10,10,2,4)
        assert D[i].c in (0,4) and G[i].c==2 and b==2
    elif F==(4,8):
        assert m==8 and (M,S,T,H)==(8,3,3,1)
        assert D[i].c==0 and b==2
    else:
        assert m==8 and F==(10,10) and (M,T)==(40,22)
        assert (b,S,D[i].c,H) in ((2,22,0,12),(3,18,0,12),
                                  (3,18,-4,10),(3,18,4,10))


def check(rows):
    cases=Counter()
    for y,v in rows:
        if v is None:same(y)
        else:different(y,v)
        cases['same' if v is None else 'different']+=1
    return cases


def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    for d in (5,8,12):
        c=Counter()
        rows=list(candidates(d,c))
        print('Conductor',d,dict(c),flush=True)
        print(check(reduce_data(rows)),flush=True)


if __name__=='__main__':
    run()
