"""Exact large-height quartic sieve. Run with Python 3.10 or newer.

Fractions are exact, inequalities on square roots use integer upper bounds,
and DELTA and SLACK are rational allowances for the height errors.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import ceil, gcd, isqrt, lcm, prod
from typing import NamedTuple

from quartic_r23_fields import fields, quadratic_rays, squarefree


# Vacuum estimates

SCALE = 10**10
DELTA = Q(1, 10**12)
SLACK = Q(2, 100000)


def upper(x):
    return Q(1+isqrt(int(x*SCALE*SCALE)), SCALE)


def at2(d):
    return 0 if d%2 == 0 else 1 if d%8 in (1,7) else -1


def at3(d):
    return (d+1)%3-1


# Use 2 and -2 to encode i and -i. Conjugating a whole mode is harmless.
def phases(ds):
    a,b,c = ds
    for i,d in enumerate(ds):
        if not i or b != c:
            yield d, at2(d), at3(d)
        elif a == 5:
            n = d//5 if d%2 else d//20
            yield d, (2*at2(n) if d%2 else 0), 2*at3(n)
        elif a == 8:
            yield d, 0, 2*at3(d//16)
        else:
            assert (a,b) in ((17,17), (17,85), (41,41))
            yield d, (1 if b==85 else -1), 2


@cache
def h2(d,x,l,m):
    """The norm squared upper bound for l*S+m*V."""
    if d%2 == 0:
        return Q(max(l*l,4*m*m),d)
    if abs(x)==2:
        return Q(l*l+m*m,d)
    return Q(max((l+m*x)**2, (m*x-Q(l,2))**2, m*m),d)


@cache
def h3(d,x,y,l,m,zabs=1):
    """The norm upper bound for l*S+m*V+U."""
    if not d%3:
        assert zabs==1
        return upper(max(h2(d,x,l,m), Q(3,d)))
    def ab2(a,b,c):
        real = a+(b*x if abs(x)==1 else 0)+(c*y if abs(y)==1 else 0)
        imag = (b*(x//2) if abs(x)==2 else 0)+(c*(y//2) if abs(y)==2 else 0)
        return real**2+imag**2
    E2 = ((1,1),(-Q(1,2),1),(0,-1))
    E3 = (1,-Q(1,3))
    if d%2:
        n = max(ab2(i*k*l,j*k*m,i) for (i,j),k in product(E2,E3))
    else:
        n = max(4*m*m, *(ab2(k*l,0,1) for k in E3))
    # On the part above level three only U survives.
    return upper(Q(max(zabs**2,n),d))


def coarse(ds):
    """Use strict lower bounds derived from the scalar vacuum inequalities."""
    a,b,c = ds
    if sum(upper(Q(1,d)) for d in ds) + DELTA < Q(2,5):
        return False
    for l,n in ((0,1),(1,5),(2,9),(3,12),(4,15),(5,18)):
        cost = Q(0)
        for i,d in enumerate(ds):
            if b==c and i and b%2:
                x = 2 if a%8==5 else 1
                if (a,b) in ((17,17),(41,41)):
                    x = -1
            else:
                x = at2(d)
            cost += upper(h2(d,x,l,1))
        if cost + DELTA < Q(n,7):
            return False
    return True


@cache
def high_fields():
    return tuple(ds for ds in fields() if coarse(ds))


# The first coordinate has coefficient l, the second m.
MODES = ((1,0),(2,-1),(1,-1)) + tuple(
    (Q(i,2),1) for i in (0,2,3,4,5,6,7,8,9,10,12,16,18,20,30,200)
)
TRIPLES = ((29,19),(36,18),(44,17),(48,17),(52,16),(60,15),(60,20),(76,14))


@cache
def prices(ds):
    return tuple((l,m,sum(upper(h2(d,x,l,m)) for d,x,y in phases(ds))+DELTA)
                 for l,m in MODES)


@cache
def prices3(ds):
    return tuple((Q(a,20),Q(b,20),sum(
        h3(d,x,y,Q(a,20),Q(b,20)) for d,x,y in phases(ds))+DELTA)
        for a,b in TRIPLES)


def lower3(ds,s,q,s3):
    return max(l*s+m*q+s3-h for l,m,h in prices3(ds))/4


def qbounds(ds,s,hi,s2):
    """Bounds for Q when s_actual lies in [s,hi] and L >= s2."""
    if s2>=1:
        return 1,0
    a = max(Q(1,7), Q(9,7)-2*hi, 2*s-1, 3*s2-1-hi,
            1-4*(1-s)+2*(1-hi)**2/(1-s2))
    b = Q(1)
    for l,m,h in prices(ds):
        t = h-l*s
        if m==1:
            b = min(b,t)
        elif m==-1:
            a = max(a,-t)
        elif t<0:
            return 1,0
    return a,b


def tvals(f,m=1):
    if f%2:
        return (m,)
    b = isqrt(7*m*f)
    return tuple(t for t in range(-b,b+1)
                 if not t%2 and 12*t*t+(m*f-4*t)**2<=3*m*f*f)


def vacuum_planes(L):
    """Linear lower bounds x*s+y*q+z on the real third vacuum moment."""
    return ((-1,-1,4*L-1),(-5,-3,12*L-3),(5,-2,-2),(1,Q(1,2),-Q(1,2)))


def coarse_g(f):
    return {4:9,6:Q(17,2),8:Q(29,4),10:Q(29,4)}.get(f,6)


def tail(ds,f,g,pair,k):
    a = 1-Q(1,f)-Q(1,g)
    s = a-Q(1,k)
    L = s*s + Q(4,f*f)+Q(4,g*g)
    l,u = qbounds(ds,s,a,L)
    t = Q(max(tvals(f,2)),f) if pair else Q(max(tvals(f)),f)+Q(max(tvals(g)),g)
    l = max(l,1-t-upper(Q(7,k)))
    if l>u:
        return False
    floor = 6 if pair else max(coarse_g(f),coarse_g(g))
    target = 4*(Q(1,floor)+SLACK)
    for x,y,z in vacuum_planes(L):
        for i,j,h in prices3(ds):
            bound = (i+x)*(s if i+x>=0 else a)+(j+y)*(l if j+y>=0 else u)+z-h
            if bound>target:
                return False
    return True


# Complementary orbit sums

@cache
def factors(n):
    values = {}
    p = 2
    while p*p<=n:
        if not n%p:
            j = 0
            while not n%p:
                n //= p
                j += 1
            values[p] = j
        p += 1
    if n>1:
        values[n] = 1
    return values


def lower_moment(m,u,v,r,s,q,L):
    """Reject by the second moment or bound R_1 on the complementary sums."""
    low = max(x*s+y*q+z for x,y,z in vacuum_planes(L))
    active = tuple(i for i,d in enumerate(r) if d%3==0)
    if not active:
        if s<low:
            return None
        low = s
    for mask in product((0,1),repeat=len(m)):
        J = [i for i,j in enumerate(mask) if j]
        if not J or gcd(prod(r[i] for i in J),prod(d for i,d in enumerate(r) if not mask[i]))>1:
            continue
        n = sum(m[i] for i in J)
        a,b = sum(u[i] for i in J),sum(v[i] for i in J)
        if b<0 or b>2*a:
            return None
        for i in J:
            G = 4*u[i]**2+(m[i]-4*u[i])**2/n
            if 2*v[i]**2>b*(m[i]-G):
                return None
        if active and all(mask[i] for i in active):
            low = max(low,s+2*b-4*a,s-b/2)
    if active:
        origin = s+sum(u[i] for i in active)
        step = Q(3,2*lcm(*(r[i] for i in active)))
        low = origin+step*ceil((low-origin)/step)
    return low


def row_bound(f):
    """Bound g_0 from an integral row with unit entry one and squared length f."""
    n = f-1
    if n%2==0:
        return Q(6)
    if f<=10:
        return coarse_g(f)
    return 6+Q(2,isqrt(n))+Q(1,n)


def same_norm(f,g,t,u):
    """Test the squared length and the indicator of the average of congruent rows."""
    return not ((f+g)%4 or (t+u)%2 or ((f+g)//4-(t+u)//2)%2)


# Rational codegrees

def symbol(d,p):
    if not d%p:
        return 0
    if p==2:
        return 1 if d%8==1 else -1
    return 1 if pow(d,(p-1)//2,p)==1 else -1


@cache
def local(ds,p):
    """Ramification index and residue degree."""
    a,b,c = ds
    if b!=c:
        signs = [symbol(d,p) for d in ds]
        return (4 if signs==[0]*3 else 2 if 0 in signs else 1,
                2 if -1 in signs else 1)
    if not a%p:
        return 4,1
    if not b%p:
        return 2,2 if symbol(a,p)<0 else 1
    if symbol(a,p)<0:
        return 1,4
    if a==5:
        eps = (1 if p%5==1 else -1)*symbol(-b//5,p)
    elif a==8:
        assert b==16
        eps = 1 if p%16 in (1,15) else -1
    else:
        assert a==17
        eps = (1 if pow(p,4,17)==1 else -1)*symbol(b//17,p)
    return 1,1 if eps==1 else 2


def dyadic(ds,code):
    poles = tuple(i for i,x in enumerate(code) if x%2==0)
    if len(poles)<2 or prod(local(ds,2))<4:
        return ()
    for bits in product((0,1),repeat=len(poles)):
        if any(bits) and sum(Q(a,code[i]) for a,i in zip(bits,poles)).denominator%2:
            return ()
    return poles


def rational_local(ds,fs,d,s):
    n = prod(ds)*prod(fs)*max(1,abs(d))
    if any(j%2 and local(ds,p)[0]!=4 for p,j in factors(n).items()):
        return False
    if d==0:
        return True
    f,g,h = fs
    simple = fs if d==1 else (h if f==g else f,)
    for p in factors(prod(simple)):
        poles = [x for x in simple if factors(x).get(p)==1]
        if not poles:
            continue
        e,r = local(ds,p)
        count = 0
        for i,x in enumerate(poles):
            if d==1:
                if (p==2 or all(y%p==0 for y in fs)) and any(
                        i!=j and not (x+y)%(p*p) for j,y in enumerate(poles)):
                    continue
            elif symbol(d,p)>=0:
                degree = 2 if d%p==0 else 1
                if (Q(1,x)+Q(degree,g)).denominator%p:
                    continue
            if r!=1 or (Q(4,x)+e*s).denominator%p==0:
                return False
            count += 1
        if count*e>4:
            return False
    return True


def algebra(fs):
    f,g,k = fs
    yield 1,fs,(1,1,1)
    if f!=g and g!=k:
        return
    if fs==(9,9,9):
        yield 0,(9,),(3,)
    for d in range(-g,g+1):
        if -2<=d<=4 or (2*g)%d:
            continue
        if d%4==1:
            if not squarefree(abs(d)):
                continue
        elif d%4 or d//4%4 not in (2,3) or not squarefree(abs(d)//4):
            continue
        if d<0 and isqrt(g//-d)**2*(-d)!=g:
            continue
        yield d,(k if f==g else f,g),(1,2)


def rational_bound(ds,fs,d,code,t):
    if d==0:
        return Q(6)
    same = dyadic(ds,fs)
    if d==1:
        bound = max(map(row_bound,fs))
        for i,j in combinations(same,2):
            if not same_norm(fs[i],fs[j],t[i],t[j]):
                return None
            bound = max(bound,row_bound((fs[i]+fs[j])//4))
        return bound
    g,f = code
    size = (2*f+(d%2)*(2*f//abs(d)))//4
    if size==2:
        return None
    bound = max(row_bound(g),row_bound(size))
    if d%8==0 and len(same)==3:
        if not same_norm(g,size,t[0],t[1]//2):
            return None
        if (g+size)//4==2:
            return None
        bound = max(bound,row_bound((g+size)//4))
    return bound


@cache
def dispatch(ds,s,p):
    return all(i*s+p<=h for i,j,h in prices(ds) if j==1)


def test_profile(fs,dslist,stat):
    s = 1-sum(Q(1,f) for f in fs)
    if s<Q(2,5):
        return
    L = s*s+4*sum(Q(1,f*f) for f in fs)
    if L>=1:
        return
    p = max(Q(1,7),Q(9,7)-2*s,2*s-1,3*L-1-s,1-4*(1-s)+2*(1-s)**2/(1-L))
    if p>1 or 4*s+p>Q(3471,1000):
        return
    ds0 = [ds for ds in dslist if dispatch(ds,s,p)]
    if not ds0:
        return
    for d,code,m in algebra(fs):
        fields = {ds:qbounds(ds,s,s,L) for ds in ds0 if rational_local(ds,fs,d,s)}
        if not fields:
            continue
        stat['local'] += len(fields)
        u = tuple(Q(i,j) for i,j in zip(m,code))
        for t in product(*(tvals(f,i) for f,i in zip(code,m))):
            v = tuple(Q(x,f) for x,f in zip(t,code))
            q = 1-sum(v)
            if q<p or q>1:
                continue
            z = lower_moment(m,u,v,code,s,q,L)
            if z is None:
                continue
            for ds,(ql,qh) in fields.items():
                if not ql<=q<=qh:
                    continue
                g0 = rational_bound(ds,fs,d,code,t)
                if g0 is None:
                    continue
                stat['third'] += 1
                if lower3(ds,s,q,z)<=Q(1,g0)+SLACK:
                    yield ds,fs,d,t


def rational_tails():
    for ds in high_fields():
        for f in range(4,14):
            for g in range(f,100):
                if f==g and g<=5:
                    continue
                for pair in range(1+int(f==g)):
                    if pair and not any(d!=1 for d,*_ in algebra((f,g,100))):
                        continue
                    if not tail(ds,f,g,pair,100):
                        continue
                    if not pair and any(p%2 and j==1 and (f%p or f==g)
                                        and local(ds,p)[1]>1 for p,j in factors(g).items()):
                        continue
                    assert not tail(ds,f,g,pair,2000)
                    yield ds,f,g,pair


def all_rational(stat):
    keys = high_fields()
    for f in range(4,14):
        for g in range(f,100):
            if f==g and g<=5:
                continue
            for k in range(g,100):
                yield from test_profile((f,g,k),keys,stat)
    tails = list(rational_tails())
    assert tails==[(C15,5,8,0),(C15,5,9,0),(C15,7,7,1)]
    print('Rational tails',tails)
    for ds,f,g,pair in tails:
        for k in range(100,2000):
            yield from test_profile((f,g,k),[ds],stat)


# Mixed quadratic pair

class Pair(NamedTuple):
    h: int
    T: int
    B: int
    n: int
    k: int


@cache
def pairs(h):
    out = []
    for m,i,j,w in quadratic_rays(h,334,1):
        if j<=0:
            continue
        for k in range(1,2001//i+1):
            T,B,n = k*i,k*j,k*k*m
            if T<2*h or T%h or n<3*T or (2000-T)**2<h*B*B:
                continue
            if 2*h*h*B*B>=n*n or (n%2 and not h%2):
                continue
            out.append(Pair(h,T,B,n,k))
    return out


@cache
def indicators(P):
    h,T,B,n,k = P
    out = []
    X,Y = isqrt(7*T),isqrt(7*T//h)
    for a,b in product(range(-X,X+1),range(-Y,Y+1)):
        if (b-T//h)%2 or (2*a-T-(h%2)*(2*b+T//h-2*B))%8:
            continue
        if n%2:
            if h%8==1:
                if (a,b)!=(2,0):
                    continue
            elif (n*a,n*b)!=(T*T-2*n,T*B):
                continue
        E = Q(T*(a*a+h*b*b)-2*h*a*b*B,4*n)
        v = Q(a*T-h*b*B,2*n)
        y = Q(b*T-a*B,2*n)
        if E<=7 and 2*h*h*y*y<=gcd(4,h) and 12*v*v+(2-4*v)**2<=6:
            out.append((a,b,E,v,y))
    return out


@cache
def targets(ds,h):
    out = []
    for l,m in MODES:
        main = 0
        other = Q(0)
        for i,(d,x,_) in enumerate(phases(ds)):
            v = h2(d,x,l,m)
            # At conductor seventeen all three conductors coincide.
            if i==ds.index(h):
                main = v
            else:
                other += upper(v)
        out.append((l,m,main,other+DELTA))
    return out


def large_bound(ds,h):
    return next(other+upper(Q(3,2)*main) for l,m,main,other in targets(ds,h)
                if l==4 and m==1)


def test(ds,P,y,s,ql,qu):
    h,T,B,n,k = P
    for l,m,main,other in targets(ds,h):
        cost = main-2*h*(m*y-Q(l*B,n))**2
        if cost<0 or l*s+m*(ql if m>=0 else qu)>other+upper(cost):
            return False
    return True


def candidates(tail,stat):
    for ds in high_fields():
        for h in ds[:1] if ds[1]==ds[2] else ds:
            maximum = large_bound(ds,h)
            assert maximum < Q(3774,1000)
            gs = (100,) if tail else tuple(g for g in range(4,100)
                      if all(j%2==0 or h%p==0 for p,j in factors(g).items()))
            for P in pairs(h):
                h,T,B,n,k = P
                big = Q(T+B*Q(isqrt(h*SCALE**2),SCALE),2)
                cap = maximum+8/big+2*upper(7/big)
                if cap<4:
                    continue
                u = Q(T,n)
                for g in gs:
                    d = Q(1,g)
                    s = 1-u-d
                    if s<Q(2,5):
                        continue
                    opts = tvals(g)
                    if 5-4*d-(upper(7*d) if tail else max(opts)*d)>cap:
                        continue
                    L = s*s+2*u*u+(0 if tail else 4*d*d)
                    low,high = qbounds(ds,s,1-u if tail else s,L)
                    if low>high:
                        continue
                    stat["outer"] += 1
                    for a,b,E,v,y in indicators(P):
                        q = 1-v
                        if tail:
                            e = upper((7-E)*d)
                            l,r = max(low,q-e),min(high,q+e)
                            if l<=r and test(ds,P,y,s,l,r):
                                yield ds,P,g,a,b,None,None,None
                        else:
                            for t in opts:
                                if E+t*t*d>7 or 5-(4+t)*d>cap:
                                    continue
                                z = q-t*d
                                if low<=z<=high and test(ds,P,y,s,z,z):
                                    yield ds,P,g,a,b,t,z,v


def mixed_bound(ds,P,g,t,a,b):
    h,T,B,n,k = P
    size = (T+h%2*(T//h-2*B))//4
    if size==2:
        return None
    if g==5:
        e,f = local(ds,5)
        if f>1 or (e==4 and n%25==0):
            return None
    if prod(local(ds,2))==4:
        if h==5 and n%2==0:
            if g in (4,8) or (g%2 and ds==C15 and factors(n)[2]%4):
                if T%(4*h) or T<8*h or (b-T//(2*h))%4:
                    return None
        if h==8 and g in (4,8) and Q(T,n).denominator%2==0:
            if not same_norm(g,size,t,a//2):
                return None
    return max(row_bound(g),row_bound(size))


def all_mixed(stat):
    for ds,P,g,a,b,t,q,w in candidates(False,stat):
        stat['targets'] += 1
        h,T,B,n,k = P
        if T==15 and h==5:
            continue
        bound = mixed_bound(ds,P,g,t,a,b)
        if bound is None:
            continue
        u,v = (Q(1,g),Q(T,n)),(Q(t,g),w)
        s = 1-sum(u)
        L = s*s+Q(4,g*g)+2*Q(T,n)**2
        z = lower_moment((1,2),u,v,(g,k),s,q,L)
        if z is None:
            continue
        stat['third'] += 1
        if lower3(ds,s,q,z)<=Q(1,bound)+SLACK:
            yield ds,h,T,B,g,t,a,b


def fifteen():
    for ds in high_fields():
        if 5 not in ds:
            continue
        for g,t in ((4,0),(5,1),(9,2)):
            s,q = Q(2,3)-Q(1,g),Q(2,3)-Q(t,g)
            assert lower3(ds,s,q,1-Q(1,g)) > Q(114,1000)


def check_planes():
    """Local eigenvalues and rational twist averages."""
    p2 = ((1,1),(-Q(1,2),1),(0,-1),(0,0))
    p3 = ((1,1),(-Q(1,3),1),(0,-Q(1,2)),(0,0))
    for (a,b),(c,d),e in product(p2,p3,(1,-Q(1,5))):
        S,V,U = a*c*e,b*c*e,a*d*e
        assert 1+V>=2*S and U>=max(5*S-2*V-2,S+Q(V-1,2))
    p2 = ((1,1),(-1,1),(0,-1),(0,0))
    p3 = ((1,1),(-Q(1,2),1),(0,-Q(1,2)),(0,0))
    for (a,b),(c,d),e in product(p2,p3,(1,-Q(1,4))):
        S,V,U = a*c*e,b*c*e,a*d*e
        G = int(a==c==e==1)
        assert U>=max(4*G-S-V-1,12*G-5*S-3*V-3)


C15,C16,C20 = (5,15,15),(8,16,16),(5,20,20)


def check_nines():
    # For the two exceptional profiles the phase is 1 or 1 +/- sqrt(-3).
    for ds,s,q,R,l,m,b in (
        (C16,Q(37,72),Q(23,36),Q(5,8),Q(17,5),Q(6,5),129),
        (C20,Q(26,45),Q(26,45),Q(4,5),Q(5,2),Q(4,3),219),
    ):
        cost = sum(h3(d,x,y,l,m,2) for d,x,y in phases(ds))
        assert l*s+m*q+R-cost-DELTA>Q(4*b,1000)


def check_tails():
    keys = high_fields()
    print('Large-height conductor triples',len(keys))
    assert len(keys)==36
    assert max(sum(upper(h2(d,x,4,1)) for d,x,_ in phases(ds))+DELTA for ds in keys)<Q(3471,1000)
    census = Counter()
    remaining = list(candidates(True,census))
    assert [(d,p.h,p.T) for d,p,*_ in remaining]==[(C15,5,15),((5,8,40),5,15)]
    print('Mixed tails',census,len(remaining))
    fifteen()


def check_rational():
    census = Counter()
    keep = list(all_rational(census))
    print('Rational profiles',census,len(keep))
    expected = {(ds,(4,8,8),1,(0,2,2))
                for ds in (C15,C16,C20,(5,8,40),(8,12,24),(5,35,35))}
    expected.add((C16,(4,8,9),1,(0,2,1)))
    for ds in (C15,C20):
        expected.add((ds,(5,8,8),1,(1,2,2)))
        expected.add((ds,(5,9,9),1,(1,1,1)))
    assert sorted(keep)==sorted(expected)


def check_mixed():
    census = Counter()
    keep = list(all_mixed(census))
    print('Mixed profiles',census,len(keep))
    expected = set()
    for ds in (C15,C20):
        for a,b in ((4,0),(6,2)):
            expected.add((ds,5,20,4,5,1,a,b))
        for g in (4,5):
            expected.add((ds,5,70,28,g,g%2,18,8))
            expected.add((C15,5,80,32,g,g%2,20,8))
    expected.add(((5,8,40),5,70,28,4,0,18,8))
    expected.add((C15,5,90,36,5,1,18,8))
    assert sorted(keep)==sorted(expected)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("The arithmetic certificate uses Python assertions")
    check_planes()
    check_nines()
    check_tails()
    check_rational()
    check_mixed()
