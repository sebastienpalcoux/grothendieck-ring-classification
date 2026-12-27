"""Four signed pairs at eight. Exact calculation to scale 100000."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import isqrt,lcm

from signed12end import parts,integral_at_two
from signedfour import codegree
from signedhigh import trace_gcd
from signedone import divs
from silverdata import f,T,B,C,M,root,upper_inverse


def base(k):
    nmax=0
    for n in range(3,len(T)):
        if 100*C[n]<=51*k:
            nmax=n
        if T[n]-2>k*k:
            break
    for e in range(nmax):
        if k%f.Hn[e] or 2000*C[e]<=k or 34*C[e]**2>=k*k:
            continue
        for n in range(max(3,e+1),nmax+1):
            for q in divs(k):
                if 100*q*C[n]>51*k:
                    break
                if q*B[e]%B[n] or (k//q)%f.Hn[n]:
                    continue
                a=q*q*B[e]//B[n]
                if a*a+1>=a*T[n-e]:
                    break
                if 8*q*q*(T[n]-2)//B[n]>2*k*k or pow(B[n]*(k//q),k.bit_length(),k):
                    continue
                yield n,e,q


def gen(k,e,n):
    opts=sorted((k>=500 and f.big(i,b,500),i,b,w,m,c) for i,b,w,m,c in f.slots(k,e,n))
    bymass=defaultdict(list)
    for r in opts:
        bymass[r[3],r[4]%k].append(r)
    cap=4*k*k-8*(T[e]-2)//B[e]
    for z,A in enumerate(opts):
        big,i,I,a,d,v=A
        if big:
            break
        for G in opts[z:]:
            _,h,H,b,g,w=G
            if v+w>cap or a+b>=k-C[e]:
                continue
            for Z in bymass.get((k-C[e]-a-b,(-M[e]-d-g)%k),()):
                _,j,J,u,m,r=Z
                if G>Z or v+w+r>cap or max(i,j,h)<2:
                    continue
                P=((e,k),)+tuple(sorted(((i,I),(h,H),(j,J))))
                if any(sum((k//b)*M[x]*T[x]**l for x,b in P)%k for l in (1,2,3)):
                    continue
                yield P,cap-v-w-r


def small(first=2,last=100000):
    for k in range(first,last+1,2):
        pars=defaultdict(list)
        for n,e,q in base(k):
            pars[e].append((n,q))
        for e,nn in pars.items():
            for P,cap in gen(k,e,max(t[0] for t in nn)):
                j=P[-1][0]
                for n,q in nn:
                    if j<n and 16*q*q*(T[n]-2)//B[n]<=cap:
                        yield P,n,q


def necessary(p):
    P,n,q=p
    e,k=P[0]
    d=q*q*B[e]//B[n]*(T[n-e]-2)
    s=trace_gcd(d,T[e],B[e],C[e])
    for r,(i,b) in enumerate(P[1:]):
        L=lcm(*(a for z,(h,a) in enumerate(P[1:]) if z!=r))
        l=k//b
        m=l*l*B[e]//B[i]
        if (s*L)%l or (s*L*(T[e]-T[i]))%k or 4*d*d*(m-1)*L%(B[e]*k):
            return False
    return sum(i for i,b in P)%2==0 or len(set(P[1:]))<3


def quick(P,n,q,W,ss):
    e,k=P[0]
    t=Q(C[e],k)
    h=3*t+root(7*t*(1-t))
    if 8*sum((Q(1,g)-Q(1,8))**2 for g in ss if g%3)>h:
        return False
    if any((sum(M[d]*(k//w)*T[d]**a for d,w in W)-
            sum(M[d]*(k//w)*T[d]**a for d,w in P))%(2*k) for a in (1,2,3)):
        return False
    X=Q(1,2)-2*sum(Q(T[i]-2,B[i]*b*b) for i,b in W)
    I=sum(upper_inverse(i,b) for i,b in P)
    return 1-I-root(8*I)<=root(X)


def isolated(i,b):
    return i%2 and b%4==2


@lru_cache(None)
def blocks(P,fs):
    # Each pair is grouped by inertia. Every block has even size here.
    A=[(2,Q(C[i],b),isolated(i,b),0,0) for i,b in P]+[(1,Q(1,g),0,g==4,g==6) for g in fs]
    V=set()
    for z in parts(tuple(range(len(A)))):
        L=[]
        for subset in z:
            size,wt,u,h,s=map(sum,zip(*(A[j] for j in subset)))
            if size%2 or not integral_at_two(wt) or h>1 or (h and s) or ((s or u) and size>2):
                break
            L.append((size,wt))
        else:
            V.add(tuple(sorted(L)))
    return V


@lru_cache(128)
def column(i,b,repeated):
    """Integral indicator coordinates. Write 2b chi(Z)/F = a + c sqrt(2)."""
    x,r=codegree(i,1,2)
    norm=B[i]
    assert x*x-2*r*r==norm and (2*r)%norm==0
    u=2*r//norm
    rows=[]
    # Q=a/b, epsilon=-c sqrt(2)/b, delta=u sqrt(2)/b.
    for a in ((C[i],) if isolated(i,b) else range(-b,b+1)):
        bound=16*b*x-norm*a*a
        if bound<0:
            continue
        h=isqrt(bound//2)
        for c in range((-h-r*a+x-1)//x,(h-r*a)//x+1):
            A,D=x*a+2*r*c,r*a+x*c
            if A%4 or D%2:
                continue
            if not repeated:
                if (b*x)%4 or (A//2-b*x//2)%2 or (D//2-b*x//4)%2:
                    continue
            if 2*(u+abs(c))>=b:
                continue
            p=A*a+2*D*c
            assert 0<=p<=16*b and x*p==norm*a*a+2*D*D
            if p*(b-C[i])+2*(b-a)**2>16*b*(b-C[i]):
                continue
            rows.append((a,p,2*(u-c)**2,2*(u+c)**2,(A//2,D//2)))
    return rows


def scaled(P,j):
    """Use k Q, 2k pi, k^2 times both costs and the budget difference."""
    i,b=P[j]
    k=P[0][1]
    l=k//b
    assert l*b==k
    for a,p,plus,minus,val in column(i,b,P.count(P[j])>1):
        v=l*(a+2*C[i])
        budget=(v-k)**2 if j else v*v-4*k*v
        yield l*a,l*p,l*l*plus,l*l*minus,budget,val


@lru_cache(None)
def indicator_lists(P,O):
    k=P[0][1]
    cap=(Q(1,2)-2*O)*k*k
    assert cap.denominator==1
    cap=int(cap)
    limits={1:16*k,2:cap,3:cap,4:0}
    rows=[list(scaled(P,j)) for j in range(4)]
    if not all(rows):
        return ()
    # In each inequality charge the minimum cost of the other three columns.
    for h,limit in limits.items():
        minima=[min(z[h] for z in L) for L in rows]
        rest=limit-sum(minima)
        if rest<0:
            return ()
        rows=[[z for z in L if z[h]<=rest+m] for L,m in zip(rows,minima)]
    # Index the largest list by unit coefficient and Parseval congruence.
    order=sorted(range(4),key=lambda j:len(rows[j]))
    by=defaultdict(list)
    for z in rows[order[-1]]:
        by[z[0],z[1]%(4*k)].append(z)
    result=[]
    for first in product(*(rows[j] for j in order[:3])):
        q,p,plus,minus,budget=map(sum,zip(*(z[:5] for z in first)))
        if p>16*k or plus>cap or minus>cap:
            continue
        for z in by.get((k-q,(-p)%(4*k)),()):
            if p+z[1]>16*k or plus+z[2]>cap or minus+z[3]>cap:
                continue
            if budget+z[4]>0 or z[0]**2+sum(v[0]**2 for v in first)>k*k:
                continue
            values=first+(z,)
            result.append((p+z[1],tuple(values[order.index(j)][5] for j in range(4))))
    return tuple(result)


def wz(P,Z):
    # Unit coefficient of W Z. On a pair this is Tr(chi(Z)/F').
    return sum(Q(2*(x*A+2*r*D),b*B[i])
               for (i,b),(A,D) in zip(P,Z) for x,r in [codegree(i,1,2)])


def run():
    assert blocks((),(6,6))=={((2,Q(1,3)),)}
    assert not blocks((),(6,8))
    S=[p for p in small() if necessary(p)]
    L=[(p,z) for p in S for z in f.ordinary(*p)]
    A=[(p,z) for p,z in L if quick(*p,*z)]
    V=[(p,z) for p,z in A if blocks(p[0],())&blocks(*z)]
    counts=len(S),len(L),len(A),len(V),len({p for p,z in V})
    assert counts==(2653,4492,1649,182,54)
    assert sum(len(set(p[0]))<4 for p,z in V)==40
    before=[]
    after=[]
    for p,y in V:
        P,n,q=p
        O=sum(Q(T[i]-2,B[i]*b*b) for i,b in y[0])
        options=indicator_lists(P,O)
        if options:
            before.append((p,y))
            # All four distinct pairs have real quadratic row fields.
            assert len(set(P))==4
            full=[z for cost,z in options if cost==16*P[0][1]]
            if full:
                after.append((p,y,full))
    p96=(((3,96),(1,6),(1,8),(3,32)),4,1)
    p168=(((3,168),(1,6),(1,8),(3,28)),4,1)
    assert {p for p,y in before}=={p96,p168}
    assert len(before)==26 and len(after)==22
    assert sum(1 for p,y,Z in after if p==p96)==20
    left=[]
    for p,y,Z in after:
        if p==p96:
            assert Z==[((-36,-26),(2,1),(4,2),(20,14))]
            assert wz(p[0],Z[0])==Q(22,3)
        else:
            assert p==p168 and len(Z)==5
            left.append(y)
    assert sorted(left)==[(((4,168),(2,28)),(4,8,8,12)),
                          (((4,168),(2,28)),(6,6,8,8))]
    print("Eight through 100000, signed, joins, preliminary, blocks, distinct signed",*counts)
    print("  after indicators and full Parseval",len(before),len(after),
          "WZ at 96",wz(p96[0],((-36,-26),(2,1),(4,2),(20,14))),
          "ordinary at 168",sorted(left))
    column.cache_clear()
    indicator_lists.cache_clear()
