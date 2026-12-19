"""Repeated residual length over Fibonacci, self-dual case.
All tuples of length two denote coefficients of 1,phi.
The only rounded quantities are outward bounds specified in the code.
"""
from fractions import Fraction as Q
from math import isqrt, gcd, prod, lcm
from itertools import combinations, combinations_with_replacement, product
from collections import Counter
from fibquad import (ZERO,ONE,N,ROOT,add,scale,mul,div,norm,conj,pos,tp,
                     integral,shapes,phi,full)
from fibdual import neg,sub,sq,mag,inside,alpha,beta
from integral import divisors,factors


def ints(x):
    assert integral(x)
    return tuple(map(int,x))


def tr(x):
    return 2*x[0]+x[1]


def fl(x):
    # Exact floor, including the case of a negative irrational part.
    a,b=x
    t=lcm(a.denominator,b.denominator)
    r=isqrt(5*int(b*t)**2)
    return (int(t*tr(x))+(r if b>=0 else -r-1))//(2*t)


def ceil(x):
    return -fl(neg(x))


def sqrtup(x):
    assert not pos(neg(x))
    if x==ZERO:
        return 0
    return Q(1+isqrt(fl(scale(x,10**16))),10**8)


def cap(g,y):
    # Upper bound for 4+T from g sqrt(T) <= b sqrt(4+T) + y.
    b=Q(517,1000)
    g=Q(fl(scale(g,10**8)),10**8)
    if g<=b:
        return None
    m=g*g-b*b
    return 4+((g*y+b*sqrtup((y*y+4*m,0)))/m)**2


def coarse(L):
    h=sub(L,(2,0))
    low=sub(ONE,div((2+sqrtup(scale(h,6)),0),L))
    a=div(h,L)
    p=mul(alpha,a)
    if not inside(mul(ROOT,sub(conj(p),p))):
        return False
    other=sub(ONE,mul(phi(2),sub(ONE,low)))
    other2=sub(ONE,div((2+sqrtup(scale(conj(h),6)),0),conj(L)))
    if pos(sub(other2,other)):
        other=other2
    f=cap(add(p,mul(beta,low)),Q(251,100))
    d=cap(add(conj(p),mul(alpha,other)),Q(96,100))
    return f is None or d is None or f*d>=norm(h)**2


def box(B,C):
    # |z|<=B, |z'|<=C.  B,C are nonnegative rational numbers.
    r=fl(div((B+C,0),ROOT))
    for b in range(-r,r+1):
        lo=max(ceil((-B,-b)),ceil((-C-b,b)))
        hi=min(fl((B,-b)),fl((C-b,b)))
        for a in range(lo,hi+1):
            yield a,b


def small(h):
    for v in box(sqrtup(h),sqrtup(conj(h))):
        w=sub(h,sq(v))
        if w==ZERO or tp(w):
            yield v


def masses(L,S):
    h=sub(L,(2,0))
    return mul(alpha,div(h,L)),mul(beta,div(sub(h,S),L))


def pair(L,S):
    h=sub(L,(2,0))
    p,y=masses(L,S)
    t=add(p,conj(p))
    b=add(y,conj(y))
    if not (inside(mul(ROOT,sub(y,conj(y)))) and
            inside(b) and not pos(sub(mag(sub(scale(t,2),ONE)),b))):
        return
    C=div(mul(sq(beta),scale(sub(scale(h,6),sq(S)),2)),L)
    f=cap(add(p,mag(y)),sqrtup(C))
    g=cap(add(conj(p),mag(conj(y))),sqrtup(conj(C)))
    if f is None or g is None or f*g>=norm(h)**2:
        return f,g


def labels():
    for i in range(-1,9):
        for m in range(1,5001):
            L=full((i,m))
            if not pos(sub((5000,0),L)):
                break
            h=sub(L,(2,0))
            if not tp(h) or not coarse(L):
                continue
            if m%2:
                opts=[ints(sub(div(L,conj(L)),ONE))]
            else:
                opts=small(scale(h,Q(3,2)))
            for w in opts:
                s=scale(w,2)
                hh=sub(scale(h,6),sq(s))
                if hh!=ZERO and not tp(hh):
                    continue
                z=pair(L,s)
                if z:
                    yield L,s,z


def directions(L,S):
    h=scale(sub(L,(2,0)),2)
    v=sorted(small(h))
    for x,y in combinations_with_replacement(v,2):
        z=sub(S,add(x,y))
        if y<=z and add(sq(x),sq(y),sq(z))==h:
            yield tuple(sorted((x,y,z),key=lambda a:(abs(norm(a)),a)))


def root(x):
    # A root in O is determined, up to sign, by its trace e.
    if not integral(x):
        return
    if x==ZERO:
        return ZERO
    x=ints(x)
    v=norm(x)
    if v<0 or isqrt(v)**2!=v:
        return
    for n in (isqrt(v),-isqrt(v)):
        t=tr(x)+2*n
        if t<0 or isqrt(t)**2!=t:
            continue
        e=isqrt(t)
        if e and x[1]%e==0:
            j=x[1]//e
        elif not e and not x[1] and x[0]>0:
            j=2*isqrt(x[0]//5)
        else:
            continue
        if (e-j)%2:
            continue
        y=(e-j)//2,j
        if sq(y)==x:
            return y


def diagonals(a,b):
    # 0<=d<=b in both embeddings, d=a mod 4.
    for j in range(ceil(div(sub(sub(conj(a),a),conj(b)),scale(ROOT,4))),
                   fl(div(add(sub(conj(a),a),b),scale(ROOT,4)))+1):
        k=add(a,(0,4*j))
        l=sub(b,k)
        for i in range(max(ceil(scale(neg(u),Q(1,4))) for u in (k,conj(k))),
                       min(fl(scale(u,Q(1,4))) for u in (l,conj(l)))+1):
            yield add(k,(4*i,0))


def dot(x,y):
    return add(*(mul(a,b) for a,b in zip(x,y)))


def cross(a,b):
    return tuple(sub(mul(a[i],b[j]),mul(a[j],b[i]))
                 for i,j in ((1,2),(2,0),(0,1)))


def outer(x,t):
    return tuple(tuple(mul(mul(a,b),t) for a in x) for b in x)


def primitive(x):
    def gg(a,b):
        while b!=ZERO:
            r=tuple(map(round,div(a,b)))
            a,b=b,sub(a,mul(b,r))
        return a
    g=ZERO
    for a in x:
        g=gg(g,ints(a))
    y=tuple(ints(div(a,g)) for a in x)
    # A balanced associate of the direction.
    while pos(sub(dot(y,y),mul(phi(2),conj(dot(y,y))))):
        y=tuple(mul(a,phi(-1)) for a in y)
    while pos(sub(conj(dot(y,y)),mul(phi(2),dot(y,y)))):
        y=tuple(mul(a,phi(1)) for a in y)
    return y


def gram(L,u):
    k=scale(L,2)
    h=dot(u,u)
    g,j,l=u
    A=add(sq(j),sq(l))
    assert l!=ZERO
    for d in diagonals(sq(g),k):
        if d==ZERO:
            yield outer((ZERO,l,neg(j)),div(k,A))
            continue
        t=root(mul(d,sub(mul(k,A),mul(h,d))))
        if t is None:
            continue
        for y in sorted({t,neg(t)}):
            b=div(sub(mul(l,y),mul(mul(g,j),d)),A)
            c=div(neg(add(mul(g,d),mul(j,b))),l)
            if integral(b) and integral(c):
                yield outer((d,ints(b),ints(c)),div(ONE,d))


def valid(L,u,G):
    for i,j in combinations_with_replacement(range(3),2):
        v=sub(mul(u[i],u[j]),G[i][j])
        if not integral(scale(v,Q(1,4 if i==j else 2))):
            return False
    if norm(L)%2 and any(add(*v)!=ZERO for v in G):
        return False
    return True


def planes(cnt):
    seen=set()
    for L,s,t in labels():
        cnt['labels']+=1
        for u in directions(L,s):
            cnt['sums']+=1
            for G in gram(L,u):
                if not valid(L,u,G):
                    continue
                v=primitive(cross(u,next(x for x in G if x!=(ZERO,)*3)))
                if any(a==ZERO and b==ZERO for a,b in zip(u,v)):
                    continue
                sig=min(tuple(sorted(zip(u,tuple(scale(b,i) for b in v))))
                        for i in (-1,1))
                if (L,sig) in seen:
                    continue
                seen.add((L,sig))
                cnt['planes']+=1
                yield L,u,v,t


def forms(L,u,v):
    h=sub(L,(2,0))
    r=dot(v,v)
    for x,y in zip(u,v):
        C=ints(add(div(sq(x),h),div(mul(sq(y),L),r)))
        a=div(sub(scale(sq(x),2),mul(h,C)),sq(h))
        b=neg(div(mul(L,mul(x,y)),sq(h)))
        yield a,b,5*gcd(norm(L),norm(r))*norm(C)**2


def best(rows):
    pairs=[]
    for ((a,b,p),(g,d,q)) in combinations(rows,2):
        e=sub(mul(a,d),mul(b,g))
        if ZERO in (e,b,d):
            continue
        cost=prod(i+1 for y in (p,q) for f,i in factors(y))
        pairs.append((cost,(a,b,p,d,q,e)))
    return min(pairs)[1] if pairs else None


def independent(a,b,p,d,q,e):
    # W=dX/e and W-1=bY/e. Use their norms to recover Tr W.
    t,r=norm(div(d,e)),norm(div(b,e))
    v=lcm(t.denominator,r.denominator)
    for i,j in product(divisors(p),divisors(q)):
        for m in (int(t*v)*i,-int(t*v)*i):
            for n in (int(r*v)*j,-int(r*v)*j):
                h=v+m-n
                k=h*h-4*v*m
                if k<0 or k%5 or isqrt(k//5)**2!=k//5:
                    continue
                for w in {isqrt(k//5),-isqrt(k//5)}:
                    W=(Q(h-w,2*v),Q(w,v))
                    X=mul(div(e,d),W)
                    if not integral(X):
                        continue
                    z=div(sub(X,a),b)
                    if integral(z):
                        yield ints(z)


def norm_reps(k):
    w=sqrtup((k,0))
    for x in box(2*w,w):
        if (pos(x) and abs(norm(x))==k and
            not pos(sub((k,0),sq(x))) and pos(sub(scale(phi(2),k),sq(x)))):
            yield x


def resultant(h,c,row):
    a,b,m=row
    A=div(add((4,0),mul(c,sq(div(a,b)))),sq(h))
    B=div(scale(mul(c,a),-2),mul(sq(b),sq(h)))
    C=div(c,mul(sq(b),sq(h)))
    t=lcm(*(i.denominator for x in (A,B,C) for i in x))
    A,B,C=(ints(scale(x,t)) for x in (A,B,C))
    for k0 in divisors(m):
        if h==ONE and k0%9:
            assert b==(3,0) and a==ZERO
            continue
        reps=list(norm_reps(k0))
        for k in (k0,-k0):
            D=scale(conj(C),k*k)
            E=scale(conj(B),k)
            F=conj(A)
            R=sub(sq(sub(mul(A,F),mul(C,D))),
                  mul(sub(mul(A,E),mul(B,D)),sub(mul(B,F),mul(C,E))))
            assert R!=ZERO
            bound=add(scale(sq(a),2),
                      scale(div(sq(b),c),Q(norm(h)**2*abs(norm(R)),2)))
            assert tp(sub((10**120,0),bound))
            assert pos(sub(phi(640),(10**120,0)))
            for x in reps:
                for j in range(-320,321):
                    if norm(x)*(1-2*(j%2))!=k:
                        continue
                    for f in (-1,1):
                        X=mul(x,scale(phi(j),f))
                        z=div(sub(X,a),b)
                        if not integral(z):
                            continue
                        z=ints(z)
                        P=div(add((4,0),mul(c,sq(z))),sq(h))
                        if integral(P) and norm(R)%norm(P)==0:
                            yield z


def candidates(L,h,c,t,rows,cnt):
    pair=best(rows)
    if pair is not None:
        cnt['independent']+=1
        yield from independent(*pair)
    elif None not in t:
        cnt['boxes']+=1
        yield from box(sqrtup(div((t[0]-4,0),c)),
                       sqrtup(div((t[1]-4,0),conj(c))))
    else:
        cnt['resultants']+=1
        assert L in ((3,0),(8,8),(16,16))
        yield from resultant(h,c,rows[1])


def tests(L,u,v,z,h,c,rows):
    T=mul(c,sq(z))
    if not integral(T):
        return False
    P=div(add((4,0),T),sq(h))
    if not integral(P) or not integral(div(P,conj(P))):
        return False
    if (norm(L)**2*norm(P))%2:
        return False
    for x,y,(a,b,m) in zip(u,v,rows):
        X=add(a,mul(b,z))
        if not integral(X) or X==ZERO or m%norm(X):
            return False
        if not integral(div(sub(mul(L,mul(z,y)),scale(x,2)),h)):
            return False
        # Relative norm and trace of nN/x.
        if not integral(div(mul(mul(sq(N),sq(L)),P),X)):
            return False
        if not integral(div(scale(mul(mul(N,L),mul(P,x)),-1),X)):
            return False
    return True


def cost(L,u,v,z,h,c,cnt):
    p,b=masses(L,add(*u))
    M=mul(p,mul(z,c))
    Y=sub(mul(b,mul(z,c)),scale(mul(beta,add(*v)),2))
    d=ints(scale(mul(c,add((4,0),mul(c,sq(z)))),norm(h)**2))
    if root(d) is not None:
        return False
    M,Y=scale(M,norm(h)),scale(Y,norm(h))
    a=tr(div(sq(M),d))
    b=tr(div(sq(Y),d))

    def fails(x,y,f):
        # sqrt(x)+sqrt(y)>2/sqrt(f)
        z=Q(4,f)-x-y
        return z<0 or z*z<4*x*y

    j=norm(d)
    r=isqrt(j)
    if r*r!=j:
        if 5*isqrt(j//5)**2!=j:
            return False
        cnt['cyclic']+=1
        return not fails(a,b,15)
    cnt['biquadratic']+=1
    m=prod(p for p,e in factors(tr(d)+2*r) if e%2 and p!=5)
    assert m>1
    l=m if m%4==1 else 4*m
    for sign in (-1,1):
        x=Q(2*sign*norm(M),r)
        y=Q(2*sign*norm(Y),r)
        if not fails(a+x,b+y,l) and not fails(a-x,b-y,5*l):
            return True
    return False


def tensor(L,u,v,z,h,c):
    # Inversion on a diagonal coefficient first, then mixed triples.
    r=dot(v,v)
    a=div(h,L)
    A=[div(neg(x),h) for x in u]
    B=[div(y,r) for y in v]

    def outer(i,j):
        return sub((2,0) if i==j else ZERO,
                   add(div(mul(u[i],u[j]),h),scale(div(mul(v[i],v[j]),r),2)))

    for i,j,k in combinations_with_replacement(range(3),3):
        C=mul(a,mul(A[i],mul(A[j],A[k])))
        D=mul(mul(r,c),mul(z,mul(B[i],mul(B[j],B[k]))))
        T=div(mul(u[i],mul(u[j],u[k])),scale(L,4))
        for x,y,w in ((i,j,k),(j,k,i),(k,i,j)):
            C=add(C,mul(r,mul(A[x],mul(B[y],B[w]))))
            T=add(T,scale(mul(u[x],outer(y,w)),Q(1,4)))
        if not integral(add(C,D,T)):
            return False
    return True


def run():
    cnt=Counter()
    left=[]
    for L,u,v,t in planes(cnt):
        h=sub(L,(2,0))
        r=dot(v,v)
        c=div(mul(L,r),h)
        rows=list(forms(L,u,v))
        if all(a==ZERO or b==ZERO for a,b in zip(u,v)):
            assert u[:2]==(ZERO,ZERO) and v[2]==ZERO
            k=ints(scale(u[2],Q(1,2)))
            if abs(norm(k))!=1:
                cnt['nonunits']+=1
                continue
            assert k in (ONE,neg(ONE),phi(1),neg(phi(-1)))
            assert abs(norm(v[0]))==abs(norm(v[1]))==1
            assert sq(div(v[1],v[0])) in (sq(k),div(ONE,sq(k)))
            cnt['axes']+=1
            continue
        for z in sorted(set(candidates(L,h,c,t,rows,cnt))):
            cnt['parameters']+=1
            if not tests(L,u,v,z,h,c,rows):
                continue
            if cost(L,u,v,z,h,c,cnt) and tensor(L,u,v,z,h,c):
                left.append((L,u,v,z))
    print('Equal Fibonacci lengths',dict(cnt))
    print('Joint Fourier tests',left)
    assert sorted(left)==[
        ((3,0),(ZERO,neg(ONE),ONE),(ONE,ONE,ONE),(2,0)),
        ((8,0),((-2,0),(2,0),(2,0)),((2,0),ONE,ONE),(2,0))]


if __name__=='__main__':
    run()
