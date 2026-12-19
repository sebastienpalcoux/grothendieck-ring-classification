"""Two fixed points, rational supplementary codegrees."""
from math import gcd,isqrt,lcm,prod
from fractions import Fraction as Q
from functools import cache
from integral import factors,divisors
from twoforms import fundamental,ord2
from twoextra import modes,square
from tritails import short,val


SCALE=10**8


@cache
def sf(n):
    return prod(p for p,v in factors(n) if v%2)


def ceilroot(a,b=1):
    return 1+isqrt(SCALE*SCALE*a//b)


@cache
def fields(c):
    # All possible squarefree norm classes in the field.
    return tuple(b for b in divisors(c) if sf(b)==b)


def height(f,l,h):
    L=lcm(12 if l%4 else 4,f,l,h)
    return L,L//2-L//f-L//l-L//h


def choices(f,l,h):
    # f,l,h are actual denominators. At equal missed
    # denominators, initially allow a quadratic pair.
    L,A=height(f,l,h)
    low=2*A*SCALE//L  # downward approximation to 2s
    x=ord2(L)
    if A<=0 or gcd(A,L) not in (1,2,4) or x>=4 and gcd(A,L)>2:
        return
    if A>2 and 5*(A*A-4)>L*L:
        return
    p=2*SCALE//(L*A)+1
    E=2*ceilroot(16,L*A)
    if h==l:
        cost=ceilroot(16,h)
    else:
        cost=ceilroot(8,l)+ceilroot(8,h)
    b=max(short(f,1 if l%4 else 3))
    d=SCALE-SCALE*b//f-cost-2
    if low+d>89500000+E+4*p or 2*low+d>141500000+E+8*p:
        return
    yield L,A


@cache
def possible(c,f,l):
    return tuple(sorted({sf(2*c*b*sf(f)*sf(l)) for b in fields(c)}))


def boundeddistinct(f,l,H,top):
    # h and l are distinct.
    s=Q(1,2)-Q(1,f)-Q(1,l)-Q(1,H)
    cap=min(int(5/(s*s)),int(1/(s*s-Q(4,H**2))) if s*H>2 else 100000)
    patterns=set()
    if cap>125:
        for h in range(H,top,4):
            yield h
        return
    for c in range(5,1+cap):
        if fundamental(c):
            patterns.update(possible(c,f,l))
    for t in patterns:
        # t=sf(h), h divisible by four, so h=4*t*x^2.
        lo=isqrt((H-1)//(4*t))+1
        for k in range(lo,1+isqrt((top-1)//(4*t))):
            yield 4*t*k*k


def lists():
    # At least two denominators below 200. The 6 mod 12 denominator
    # if present is treated first and bounded independently by 312.
    for f in range(5,5000):
        if not short(f,3):
            continue
        for l in range(6,312,12):
            if not short(f,1):
                break
            if f>=200 and l>=200:
                continue
            top=30000 if f<200 else 200
            for h in boundeddistinct(f,l,8,top):
                yield f,l,h
        for l in range(8,200,4):
            top=30000 if f<200 else 200
            yield f,l,l
            for h in boundeddistinct(f,l,l+4,top):
                yield f,l,h


@cache
def fieldrange(cap):
    return tuple(c for c in range(5,1+min(cap,4095)) if fundamental(c))


@cache
def normclasses(c,F):
    return tuple(x for x in fields(c) if sf(2*x*c)==F)


@cache
def capfield(c):
    return ceilroot(1,c)


def possiblefields(f,l,h,L,A):
    cmax=5*L*L//(A*A)
    if A>2:
        cmax=min(cmax,L*L//(A*A-4))
    assert cmax<=72000
    F=sf(sf(f)*sf(l)*sf(h))
    for c in fieldrange(cmax):
        if h!=l and not normclasses(c,F):
            continue
        yield c


def moment(c,f,l,h,L,A):
    p=2*SCALE//(L*A)+1
    E=2*ceilroot(16,L*A)
    high=min(j*capfield(c)+2*i*p+E-i*A*SCALE//L for i,j in modes(c) if i>=0)
    # Include also the trace window from the first and second moments.
    T=2*SCALE//(f*f)+2*SCALE//(l*l)+2*SCALE//(h*h)+3*SCALE//16+(
        SCALE//144 if l%4 else 0)+SCALE*A*A//(L*L)+SCALE*(f-4)**2//(16*f*f)
    s=A*SCALE//L
    low=max(5*SCALE//26-2*(s+1),3*T-7*SCALE//8-s-1,
            -2*SCALE+4*s+2*(3*SCALE//4-s-1)**2//(7*SCALE//8-T))
    if high<low:
        return
    for R in (8,6):
        cost=1 if l%4 or R==8 else 3
        b=short(f,cost)
        if not b:
            continue
        if h==l:
            upper=ceilroot(2*R,l)
        else:
            if l%4:
                if l>306:continue
                up=1+l//6
            else:
                up=max(val(l,R))
            upper=up*SCALE//l+ceilroot(R,h)+1
        if SCALE-max(b)*SCALE//f-1-upper>high:
            continue
        if h!=l and l%4==0 and l<h:
            # Retain largest two small-entry evaluations, with
            # one Cauchy-Schwarz bound at the largest denominator.
            if f>=h:
                old=max(val(h,R))
                upper=up*SCALE//l+old*SCALE//h+2
                if SCALE-max(b)*SCALE//f-1-upper>high:
                    continue
        return True
    return False


@cache
def fundamentalunit(c):
    # cf. twoforms.unit, using bisection for the possible cube.
    s=c if c%4 else c//4
    z=isqrt(s)
    m,a,b=0,1,z
    x,y=0,1
    while True:
        x,y=y,b*y+x
        if y>1 and isqrt((y*y-1)//s)**2*s==y*y-1:
            break
        m=a*b-m
        a=(s-m*m)//a
        b=(z+m)//a
    t=2*y
    if c%8==5:
        lo,hi=2,t
        while hi>lo+1:
            q=(hi+lo)//2
            if q**3-3*q<t:
                lo=q
            else:
                hi=q
        if hi**3-3*hi==t and c*isqrt((hi*hi-4)//c)**2==hi*hi-4:
            return hi
    return t


@cache
def fundamentalpair(c):
    t=fundamentalunit(c)
    return (1,next(b for b in fields(c) if (t+2)%b==0 and square((t+2)//b)))


def parity(c,f,l,h,L,A):
    t=fundamentalunit(c)
    if c*A*A*(t-2)>L*L*(t+2):return
    for B in fundamentalpair(c):
        if c*max(0,B*A*A-4)>L*L*B:
            continue
        D=sf(2*c*B*sf(f))
        if h==l:
            d=D if D%4==1 else 4*D
            if d!=1 and (d>h or 2*h%d or h*h%d):
                continue
        else:
            if sf(sf(l)*sf(h))!=D:
                continue
            d=1
        yield B,d


@cache
def traces(c):
    t=fundamentalunit(c)
    o=[2,t]
    while len(o)<34:
        o.append(o[-1]*t-o[-2])
    return o


def spectra(counts):
    for f,l,h in lists():
        for L,A in choices(f,l,h):
            counts['initial']+=1
            for c in possiblefields(f,l,h,L,A):
                for B,d in parity(c,f,l,h,L,A):
                    counts['spectra']+=1
                    if moment(c,f,l,h,L,A):
                        counts['moments']+=1
                        yield c,B,f,l,h,L,A,d
