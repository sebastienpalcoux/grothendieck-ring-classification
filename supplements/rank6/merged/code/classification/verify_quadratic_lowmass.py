"""Exact necessary tests on rational codegrees at rank six, quadratic FP field.
Uses only Python standard library. Run this file directly.
"""
from collections import Counter
from functools import cache
from itertools import permutations, product
from fractions import Fraction as F
from math import gcd, isqrt
from functools import reduce

perms = tuple((0,) + p for p in permutations(range(1,6)))
e = (1,0,0,0,0,0)
inds = range(6)

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

@cache
def sphere(norm, n):
    if n == 0:
        return ((),) if norm == 0 else ()
    bound = isqrt(norm)
    return tuple((i,)+r for i in range(-bound,bound+1)
                 for r in sphere(norm-i*i,n-1))

def normalize(b):
    return b if next(x for x in b if x)>0 else tuple(-x for x in b)

def move(g,p):
    d,a,b=g
    return d,tuple(a[i] for i in p),normalize(tuple(b[i] for i in p)) if b else ()

def fundamental(d):
    n=d if d%4==1 else d//4
    return (d%4==1 or (d%4==0 and n%4 in (2,3))) and all(n%(j*j) for j in range(2,isqrt(abs(n))+1))

@cache
def groups(f,m):
    if m==1:
        return tuple((0,(1,)+v,()) for v in sphere(f-1,5) if min(v)<0)
    assert m==2
    out=[]
    for d in range(-2*f,2*f+1):
        if d==0 or (2*f)%abs(d) or (d!=1 and not fundamental(d)):continue
        bs=[(0,)+v for v in sphere(2*f//abs(d),5) if next(x for x in v if x)>0]
        for vs in sphere(2*f-4,5):
            a=(2,)+vs
            if min(vs)>=0:continue
            for b in bs:
                if not dot(a,b) and all((x-d*y)%2==0 for x,y in zip(a,b)):
                    out.append((d,a,b))
    return tuple(out)

def det(a):
    if len(a)==1:return a[0][0]
    return sum((-1)**i*x*det([row[:i]+row[i+1:] for row in a[1:]])
               for i,x in enumerate(a[0]) if x)

def egcd(a,b):
    if b==0:return abs(a),1 if a>0 else -1,0
    g,x,y=egcd(b,a%b)
    return g,y,x-(a//b)*y

def bezout(v):
    z=[];g=0
    for x in v:
        g,aa,bb=egcd(g,x)
        z=[t*aa for t in z]+[bb]
    assert dot(z,v)==1
    return z

def classify(fs,gs):
    rows=[r[1:] for d,a,b in gs for r in (a,b) if r]
    v=[0]+[(-1)**j*det([r[:j]+r[j+1:] for r in rows]) for j in range(5)]
    common=reduce(gcd,v)
    if not common:return
    v=tuple(x//common for x in v)
    v=normalize(v)
    if min(v)<0:return
    s=1-sum(F(1,f)*(1+(g[0]!=0)) for f,g in zip(fs,gs))
    h=tuple((e[i]-sum(F(g[1][i],f) for f,g in zip(fs,gs)))/s for i in inds)
    Q=dot(v,v)
    if any(h[i].denominator!=1 or h[i]<1 for i in inds if not v[i]):return
    if not any(all((not d or d>0 or b[p[i]]==-b[i]) and a[p[i]]==a[i]
                   and (d<=0 or b[p[i]]==b[i]) for d,a,b in gs for i in inds)
               and all(h[p[i]]==h[i] and v[p[i]]==v[i] for i in inds)
               for p in perms):return
    # The only dimensions projected away from v are integral. The even more
    # permissive test below needs just integrality and positivity at these labels.
    def base(i,j,k):
        c=s*h[i]*h[j]*h[k]+(h[i]*v[j]*v[k]+h[j]*v[i]*v[k]+h[k]*v[i]*v[j])/Q
        for f,(d,a,b) in zip(fs,gs):
            w=a[i]*a[j]*a[k]
            if d:
                w+=d*b[i]*b[j]*a[k]+abs(d)*(b[i]*a[j]*b[k]+a[i]*b[j]*b[k])
            c+=F(w,4*f if d else f)
        return c
    z=bezout(v)
    nonzero=[i for i in inds if z[i]]
    t=(-sum(z[i]*z[j]*z[k]*base(i,j,k) for i,j,k in product(nonzero,repeat=3)))%1
    for i,j,k in product(inds,repeat=3):
        w=v[i]*v[j]*v[k]
        c=base(i,j,k)+w*t
        if c.denominator!=1 or (not w and c<0):return
    return (h,v,t)

def search(tup):
    freq=Counter(tup)
    fs=tuple(sorted(freq,key=lambda f:len(groups(f,freq[f]))))
    count=0;examples=[]
    def extend(gs,rows,stab):
        nonlocal count
        if len(gs)==len(fs):
            cand=classify(fs,gs)
            if cand:
                count+=1
                examples.append((gs,cand))
            return
        f=fs[len(gs)]
        rest={g for g in groups(f,freq[f]) if all(dot(r,q)==0 for q in g[1:] if q for r in rows)}
        while rest:
            g=min(rest)
            orbs={move(g,p) for p in stab}
            rest-=orbs
            extend(gs+[g],rows+[q for q in g[1:] if q],tuple(p for p in stab if move(g,p)==g))
    extend([],[],perms)
    return count,examples

def small_tuples(threshold=F(19,20)):
    # With the first three denominators fixed, their residual upper bound
    # 1/a+1/b+1/c+1/h>19/20 gives finite bounds at each step.
    def extend(xs, left, mass):
        if not left:
            if threshold<mass<1:yield xs
            return
        for den in range(xs[-1] if xs else 3, int(left/(threshold-mass))+1):
            if mass+F(left,den)<=threshold:break
            if mass+F(1,den)>=1:continue
            yield from extend(xs+(den,),left-1,mass+F(1,den))
    return [t for t in extend((),4,F(0)) if t[:3] not in [(3,3,4),(3,3,6)]]

def check():
    data={}
    for tup in small_tuples():
        count,examples=search(tup)
        integral_types=Counter()
        survivors=[]
        for gs,(h,v,t) in examples:
            dims=tuple(sorted(int(x) for x,y in zip(h,v) if not y))
            integral_types[dims]+=1
            if len(dims)==1:survivors.append((dot(v,v),t))
        data[tup]=(count,sorted(survivors))
        print(tup, count, dict(integral_types), sorted(survivors))
    check_1785()
    check_fifteenth()
    assert data=={
        (3,3,5,8):(1,[]),
        (3,3,5,9):(2,[]),
        (3,3,5,10):(0,[]),
        (3,3,5,11):(2,[(21,F(18,49)),(21,F(31,49))]),
        (3,3,7,7):(2,[(21,F(0))]),
        (3,4,4,7):(4,[(8,F(1,4)),(8,F(3,4))]),
        (3,4,4,8):(2,[]),
        (3,4,5,5):(1,[])
    }
    assert [r for r in range(1,86) if r%8==5 and fundamental(21*r)
            and all(any((r*y*y-1)%p==0 for y in range(p)) for p in (3,7))]==[37,85]
    assert all(isqrt(37+777*y*y)**2!=37+777*y*y for y in range(3))
    assert [c for c in range(401,561) if fundamental(c) and c%55==0]==[440]
    assert [c for c in range(401,446) if fundamental(c)
            and all(any((c*y*y-4)%p==0 for y in range(p)) for p in (3,7))]==[421,424,445]

def check_fifteenth():
    expected={
        (3,3,5,12):(2,(1,1,1)), (3,4,5,6):(0,()),
        (3,4,4,9):(4,(1,1,2)), (3,3,5,13):(2,(1,1,1)),
        (3,3,5,14):(0,()), (3,3,7,8):(0,())
    }
    extra=set(small_tuples(F(14,15)))-set(small_tuples())-{(4,4,4,5)}
    assert extra==set(expected)
    for tup in sorted(extra):
        count,examples=search(tup)
        num,dims=expected[tup]
        assert count==num
        for gs,(h,v,t) in examples:
            assert tuple(sorted(x for x,y in zip(h,v) if not y))==dims
            if tup==(3,4,4,9):
                assert dot(v,v)==6 and t in (F(1,3),F(2,3))
    print("additional profiles below mass 1/15 checked",sorted(extra))

def check_1785():
    # The three rational codegree groups are sorted 3,7,4 by sphere size.
    candidates=[(gs,h,v) for gs,(h,v,t) in search((3,4,4,7))[1] if t==F(1,4)]
    assert len(candidates)==1
    gs,h,v=candidates[0]
    a3=gs[0][1];a7=gs[1][1]
    _,a4,b4=gs[2]
    assert [dot(x,x) for x in (a3,a7,a4,b4)]==[3,7,8,8]
    tr=[2*x+42*y for x,y in zip(h,v)]
    block=[]
    for r in range(-4,5):
        n=2+r*r+(2-r)**2
        if n<=16 and 4*r>=2*n-16 and all((x+a+(r-1)*b)%4==0 for x,a,b in zip(tr,a4,b4)):
            block.append(r)
    assert block==[3]
    types=[]
    for n in (4,12,28,84):
        for eps,c3,c7 in product((1,-1), range(-2,3), range(-4,5)):
            w=[x/n+F(eps*a,4)+F(c3*b,3)+F(c7*c,7)
               for x,a,b,c in zip(tr,a4,a3,a7)]
            if w[0]!=0 or any(x<0 or x.denominator!=1 for x in w):continue
            if c3*n%3 or c7*n%7:continue
            types.append((n,eps,c3,c7))
    assert types==[(4,-1,0,0),(12,1,-2,0),(28,1,0,-4),(84,-1,1,1)]
    print("saturated exceptional types",types)

if __name__=='__main__':check()
