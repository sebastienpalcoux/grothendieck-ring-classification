"""One extra twist-one label. Static and moving complementary codegrees.

c is the quadratic field discriminant. Each pair uses the reciprocal
mass, indicator mean and variance (s,q,w) or (z,U,W). N and M denote
the two squarefree classes B_n and B_m. All endpoints are rational.
"""
from fractions import Fraction as Q
from functools import cache
from itertools import product, permutations, combinations
from math import gcd, isqrt, lcm
from integral import divisors
from twoforms import test, records, sf, unit, ord2, v2, egypt


def square(z):
    return z>=0 and isqrt(z.numerator*z.denominator)**2==z.numerator*z.denominator


def modes(c):
    if c%8==5:
        return [(0,1),(2,2),(4,3)]
    if c%2:
        return [(0,1)]
    return [(-2,2),(2,2)]


@cache
def seq(c):
    a=unit(c)
    b=sf(a+2)
    t=[2,a]
    while len(t)<34:
        t.append(a*t[-1]-t[-2])
    return [(x,B,isqrt((x+2)//B))
            for i,x in enumerate(t) for B in [b if i%2 else 1]]


def means(l,h,y,j):
    s=Q(1,4)+Q(1,h)-Q(1,l)
    q=1-Q(y,l)-Q(j,h)
    w=s*(5+Q(j*j,h)-Q(y*y,l))-q*q
    return s,q,w


@cache
def evaluations(c,i,A,Y,q,w,paired=False):
    # Pair of index i and mass Y. Include both signs for the
    # difference in the indicator values. Return the scale and
    # squared coordinates on all indicated operators.
    t,B,C=seq(c)[i]
    if A!=B:
        return ()
    b=C/Y
    if b%1 or b*b*B%c or b*B*C%c:
        return ()
    b=int(b)
    if c==5 and b%2==0 and i%3 and not paired:
        return ()
    if b%2 and B%2 and q!=Y:
        return ()
    dx=B*w/c
    u=dx.numerator*dx.denominator
    if not square(dx) or (b*isqrt(u))%dx.denominator:
        return ()
    g=b*isqrt(u)//dx.denominator
    if not square(w*(t-2)):
        return ()
    d=Q(isqrt(w.numerator*w.denominator*(t-2)),w.denominator)
    out=[]
    for y in sorted({d,-d}):
        T=(2*q+y)/Y
        N=(T*T-c*g*g)/4
        if T%1 or N%1:
            continue
        if not (b*b*B)%2 and (N%2 or T%2 or c%2 and N%4):
            continue
        P=tuple(((a*Y+q)**2*(t-2)-4*y*(a*Y+q)+4*w)/(t+2)
                for a,x in modes(c))
        if all(c*x<=p*p for x,(a,p) in zip(P,modes(c))):
            out.append((b,P))
    return tuple(out)


def charges(l,h,v,f):
    rows=[(-1,1,1),(0,0,1)] if v==0 else [(0,0,0),(-1,0,1)]
    for u in rows:
        for w in sorted(set(permutations(u))):
            if any(x%4 and b for b,x in zip(w,f)):
                continue
            E=max(ord2(x) for x in (l,h))
            B=max(E,*(ord2(x) for x in f))
            if (not v and B!=E) or (v and any(w) and B<=E):
                continue
            if any(w) and any((ord2(x)==B)!=(b!=0) for b,x in zip(w,f)):
                continue
            if any((2-b*Q(x,4))*lcm(h,l)%x for b,x in zip(w,f)):
                continue
            if 2*v*v+sum(x*x for x in w)==4:
                if Q(v,l)+Q(v,h)+sum(Q(b,x) for b,x in zip(w,f))!=Q(1,4):
                    continue
            yield w


@cache
def periods(c,l,h,f):
    M=lcm(l,h,*f)
    A=M//4-M//l+M//h
    if gcd(M,A) not in (1,2,4) or M%8==0 and gcd(M,A)>2:
        return ()
    t=unit(c)
    b=sf(t+2)
    if c*(A*A-4)>M*M:
        return ()
    mod=lcm(M,A*A*b)
    x,y=2,t%mod
    out=set()
    n=0
    while True:
        n+=1
        B=b if n%2 else 1
        if not (y-2)%M and not (y+2)%(B*A*A):
            out.add(B)
        x,y=y,(t*y-x)%mod
        if x==2 and y==t%mod and n%2==0:
            break
    return tuple(sorted(out))


def static_moment(c,h,j,f,charges):
    # Either all rational evaluations or a conjugate pair over K.
    # A nonreal pair contributes real equal evaluations and R=6.
    g=lcm(*f,h)
    for pair in [(),*combinations(range(3),2)]:
        if pair:
            a,b=pair
            if f[a]!=f[b] or charges[a]!=charges[b]:
                continue
        for real in ([True,False] if pair else [True]):
            n=(3 if real else 1)*g-(g//h)*j*j
            if n<0:
                continue

            def choices(i,x):
                if x%2:
                    return [1]
                t=isqrt(n*x//g)
                if real and i in pair:
                    return range(-t,t+1)
                return range(-t+t%2,t+1,2)

            for y in product(*(choices(i,x) for i,x in enumerate(f))):
                if pair and y[a]!=y[b]:
                    continue
                if sum(t*(g//x) for t,x in zip(y,f))!=(g//h)*j:
                    continue
                d=n-sum(t*t*(g//x) for t,x in zip(y,f))
                if d==0:
                    return True
                if d>0 and pair and real and f[a]%2==0:
                    r=Q(2*d*f[a],g*c)
                    if r.denominator==1 and square(r):
                        return True
    return False


def static():
    found=set()
    for (c,l,h,y,j),rows in records()[1]:
        s,q,w=means(l,h,y,j)
        for f in egypt(Q(1,4)-Q(1,h),3,5):
            if any(2*lcm(l,h)%x for x in f):
                continue
            for B in periods(c,l,h,f):
                for v in sorted({p[0] for p in rows}):
                    for b in charges(l,h,v,f):
                        if not static_moment(c,h,j,f,b):
                            continue
                        assert any(c*max(0,abs(a*s+q)-Q(1,100000))**2>C*C
                                   for a,C in modes(c))
                        for i in range(1,33):
                            T,N,C=seq(c)[i]
                            g=lcm(l,h,*f)
                            if N!=B or C%(s*g) or (T-2)%g:
                                continue
                            if c*(T-2)*s*s>T+2:
                                continue
                            m=2*ord2(int(C/s))+(N%2==0)
                            if m<=4 or (v==0)!=(2*ord2(l)==m) or (v==0)!=(2*ord2(h)==m):
                                continue
                            if any((z!=0)!=(2*ord2(x)==m) for x,z in zip(f,b)):
                                continue
                            if evaluations(c,i,N,s,q,w):
                                for V,m0,t,D,d in rows:
                                    if V==v:
                                        found.add((c,i,l,h,y,j,v,b,f,m0))
    return sorted(found)


def moving():
    # n is the entry of 4S_B on the rational row and r the entry
    # on the supplementary pair. a is the rational evaluation.
    for (c,l,h,y,j),rows in records()[1]:
        s,q,w=means(l,h,y,j)
        b=sf(unit(c)+2)
        for N,M in product(sorted({1,b}),repeat=2):
            if not square(w*N/c):
                continue
            for f in divisors(2*lcm(l,h)):
                z=Q(1,4)-Q(1,h)-Q(1,f)
                if z<=0 or not square(f*l*N*M):
                    continue
                if f%4==2 and c%2:
                    continue
                K=lcm(l,h,f)
                if c*(s*s-Q(4,K*K))>1:
                    continue
                for v in sorted({row[0] for row in rows}):
                    if v==0 and ord2(f)!=ord2(l):
                        continue
                    if v and c==5 and ord2(f)>=1-v2(s):
                        continue
                    for r in ([0,1] if v==0 else [0]):
                        n=1-v-2*r
                        if (2-n*Q(f,4))*lcm(l,h)%f:
                            continue
                        # The sharper pairing applies only at equality
                        # in the column norm. Here the two entries r agree.
                        assert 2*v*v+n*n+2*r*r < 4
                        B=isqrt(f*(3*h-j*j)//h)
                        for a in ([1] if f%2 else range(-B+B%2,B+1,2)):
                            A=3-Q(j*j,h)-Q(a*a,f)
                            U=Q(j,h)-Q(a,f)
                            if q*q+2*Q(y*y,l*l)+2*Q(j*j,h*h)+2*Q(a*a,f*f)+U*U>1:
                                continue
                            W=z*A-U*U
                            if square(W*M/c):
                                yield (c,l,h,y,j,s,q,w,N,M,f,z,v,r,n,a,U,W,rows)


def unbounded(X):
    # Both indices above 32.
    c,l,h,y,j,s,q,w,N,M,f,z,v,r,n,a,U,W,rows=X
    e=Q(1,1000)
    if c*(s*s+z*z-2*e)>1:
        return False
    for g,C in modes(c):
        if c*(max(0,abs(q+g*s)-e)**2+max(0,abs(U+g*z)-e)**2)>C*C:
            return False
    return True


def indices(X):
    # Supplementary index m<=32. Index zero stands for i>32.
    c,l,h,y,j,s,q,w,N,M,f,z,v,r,n,a,U,W,rows=X
    cls=max(ord2(x) for x in (l,h,f))
    E=ord2(l)
    for m in range(1,33):
        t,A,G=seq(c)[m]
        if M!=A:
            continue
        for b,P in evaluations(c,m,M,z,U,W):
            if Q(b*r,4)%1:
                continue
            x=2*ord2(b)+(M%2==0)
            if v==0 and (x>2*E or (x==2*E)!=(r==1)):
                continue
            K=lcm(l,h,f,b*M//gcd(N,M))
            if s*K%1:
                continue
            if c*(z*z*Q(t-2,t+2)+s*s-Q(4,N*K*K))>1:
                continue
            for i in range(m+1,33):
                T,B,C=seq(c)[i]
                if B!=N or C%(K*s):
                    continue
                if (s*(T-2)+z*(t-2))%1 or (z*(t-2)*(T-t))%1:
                    continue
                e=2*ord2(int(C/s))+(N%2==0)
                if (e==x)!=bool(r) or (e==2*ord2(f))!=bool(n):
                    continue
                if v==0 and e!=2*E or v and e<=max(2*cls,x):
                    continue
                if c*(z*z*Q(t-2,t+2)+s*s*Q(T-2,T+2))>1:
                    continue
                for k,Z in evaluations(c,i,N,s,q,w):
                    if all(c*(x1+x2)<=C0*C0 for x1,x2,(_,C0) in zip(P,Z,modes(c))):
                        yield i,m
            if c*(z*z*Q(t-2,t+2)+s*s-Q(1,10**7))>1:
                continue
            if all(c*(x1+max(0,abs(q+a0*s)-Q(1,100000))**2)<=C0*C0
                   for x1,(a0,C0) in zip(P,modes(c))):
                yield 0,m


def extend(data):
    # One more rational label, with entries x,z on L in S,V.
    c,L,H,Y,J,s,q,w,N,M,f,mass,v,r,n,a,U,W,rows=data
    for v1,m,t,D,b in rows:
        if v1!=v:
            continue
        sl=Q(2+m,L)-Q(1+v,4)
        vl=Q(2*Y+t,L)-1-Q(b,2)
        if sl*H%1 or vl*H%1:
            continue
        g=gcd(f,L)
        for x0 in range(-g,g+1):
            x=Q(x0,g)
            if (x*L-n)%2 or (L//2-2-m-x*L)%2:
                continue
            sx=Q(2,f)-Q(n,4)+x
            if sx*H%1:
                continue
            sa=(1-Q(2+m,L)-Q(1,2)-x)/2
            if Q(2+m*m,L*L)+Q(1+v*v,8)+sl*sl+x*x+2*sa*sa>(1+Q(m,L))/2:
                continue
            b1=-b
            if f*b1%4:
                continue
            for t0 in range(-g,g+1):
                z=Q(t0,g)
                if (L-2*Y-t-z*L)%4:
                    continue
                vx=Q(2*a,f)-Q(b1,2)+z
                if vx*H%1:
                    continue
                va=(1-Q(2*Y+t,L)-z)/2
                if Q(2*Y*Y+t*t,L*L)+Q(b*b,2)+vl*vl+z*z+2*va*va>1:
                    continue
                if f%2 and z!=x:
                    continue
                for h in range(-f//2,f+1):
                    if (f-2-x*f-h)%2:
                        continue
                    for k in range(-f,f+1):
                        if (f-2*a-z*f-k)%4 and f%2==0:
                            continue
                        if f%2 and h!=k:
                            continue
                        if test(L,Y,H,J,v,m,t,D,b,(f,a,n,x,z,b1,h,k)):
                            yield (v,m,t,D,b,x,z,h,k)


def run():
    print("One extra label, static triples")
    end=static()
    for row in end:
        print(row)
        c,i,l,h,y,j,v,b,f,m0=row
        assert (l,y,v,b,m0)==(8,2,1,(0,0,0),2)
        assert (c,i,h,f) in [(5,6,10,(10,40,40)),(8,2,16,(16,16,16))]
    big=[]
    small=[]
    for data in moving():
        key=data[:5]+(data[10],)
        a=unbounded(data)
        b=list(indices(data))
        if a:
            big.append(key)
        if b:
            small.append(key)
        if a or b:
            assert not list(extend(data))
    print("One extra label, moving pair above 32",sorted(set(big)))
    print("One extra label, moving pair at most 32",sorted(set(small)))


if __name__=="__main__":
    run()
