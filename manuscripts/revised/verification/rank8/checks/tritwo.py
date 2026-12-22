"""Two shared negative positions, the negative four missed."""
from math import isqrt, lcm, gcd
from itertools import product
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement as comb
from integral import divisors
from twoforms import sf, ord2, v2, fundamental
from twoextra import seq, square, modes
from tworanges import root
from trimove import rho
from tritails import val


def lower(s):
    return max(Q(7,8)-2*s,2-8*s)


def upper(c,s,p):
    return min(z*root(Q(1,c))-j*s+2*j*p+2*root(8*p)
               for j,z in modes(c) if j>=0)


@cache
def den(k,B):
    return tuple(sorted(f for f in divisors(k) if f>=8 and f%4==0
                        and 2*ord2(f)<2*ord2(k)+ord2(B)))


@cache
def pack(c,n,k):
    t,B,C=seq(c)[n]
    s=Q(C,k)
    E=den(k,B)
    if not E:return ()
    out=[]
    for f,l,h in comb(E,3):
        if Q(1,f)+Q(1,l)+Q(1,h)+s!=Q(1,2):continue
        if f!=l and l!=h and not square(2*c*B*f*l*h):continue
        if (t-2)%(lcm(4,f,l,h)//2):continue
        out.append((0,0,f,l,h))
    for i in range(1,n):
        t0,Bi,Ci=seq(c)[i]
        for f in E:
            r=Q(1,2)-s-Q(1,f)
            if not square(2*f*B*Bi) or r<=0:continue
            b=Ci/r
            if b%2 or k%b or k*B%(b*Bi) or b*b*Bi%c or b*Bi*Ci%c:continue
            if 2*v2(b)+ord2(Bi)>=2*v2(k)+ord2(B):continue
            if c*(rho(t0)*r*r+rho(t)*s*s)>1:continue
            out.append((i,int(b),f,0,0))
    return tuple(out)


def bounded():
    for c in range(5,321):
        if not fundamental(c) or c==5:continue
        for n,(t,B,C) in enumerate(seq(c)):
            if not n:continue
            if t>=800:break
            for k in range(4,1+min(8*C,isqrt(12800//B)),4):
                if 2*C>=k or k*k*B%c or k*B*C%c:continue
                if 2*ord2(k)+ord2(B)<5:continue
                # D = k (1 + u^n)/C > k T_n/C, for either norm class B.
                if k*t>=1600*C:continue
                s=Q(C,k)
                if c*s*s*rho(t)>1:continue
                p=s/t
                if lower(s)>upper(c,s,p):continue
                for key in pack(c,n,k):
                    yield c,n,k,*key


@cache
def groups():
    # At five use L for the rational denominators, otherwise
    # the bound on the index-three scale and a rational denominator.
    out=set()
    for L in range(8,900,4):
        E=den(2*L,1)
        for f,l,h in comb(E,3):
            if lcm(4,f,l,h)!=L:continue
            s=Q(1,2)-Q(1,f)-Q(1,l)-Q(1,h)
            if s<Q(1,8):continue
            e=1-v2(s)
            if e<=ord2(L):continue
            if gcd(int(L*s),L)>2:continue
            p=min(s/18,2/(s*L*L))
            if lower(s)>upper(5,s,p):continue
            for B in [1,5]:
                if f!=l and l!=h and not square(10*B*f*l*h):continue
                out.add((B,0,0,f,l,h))
    for i in (3,):
        t,A,C=seq(5)[i]
        for B in [1,5]:
            for f in range(8,900,4):
                if not square(2*B*A*f):continue
                for b in range(4,800,4):
                    if b*b*A%5 or b*A*C%5:continue
                    r=Q(C,b)
                    s=Q(1,2)-r-Q(1,f)
                    if s<Q(1,8):continue
                    e=1-v2(s)
                    if e<=max(ord2(b),ord2(f)):continue
                    if 5*(s*s*rho(seq(5)[i+3][0])+r*r*rho(t))>1:continue
                    p=min(s/seq(5)[i+3][0],2/(s*lcm(b,f)**2))
                    if lower(s)>upper(5,s,p):continue
                    out.add((B,i,b,f,0,0))
    return sorted(out)


def static(c,B,f,l,h):
    # Generate mean, cost and square contribution in the image
    # of the normalized vacuum sum.
    a,b,t=(h,l,f) if l==h else (f,l,h)
    if a!=b:
        for u in val(a,8):
            for v in val(b,8):
                for w in val(t,8):
                    yield (Q(u,a)+Q(v,b)+Q(w,t),
                           Q(u*u,a)+Q(v*v,b)+Q(w*w,t),
                           2*(Q(u*u,a*a)+Q(v*v,b*b)+Q(w*w,t*t)))
        return
    # Field discriminant of the pair, up to squareclass, from the determinant.
    d=sf(2*c*B*t)
    if d!=1 and (a*a%d or 2*a%d):return
    if d==1:
        for x in val(a,8):
            for y in val(a,8):
                if y<x:continue
                for z in val(t,8):
                    yield Q(x+y,a)+Q(z,t),Q(x*x+y*y,a)+Q(z*z,t),2*(Q(x*x+y*y,a*a)+Q(z*z,t*t))
    # An equal conjugate pair. Include the possibility of a
    # Gaussian pair even when the absolute squareclass is 1.
    for x in range(-isqrt(4*a),isqrt(4*a)+1):
        for y in range(isqrt(4*a//5)+1 if d==5 else 1):
            if (x-y)%2:continue
            for z in val(t,8):
                yield Q(2*x,a)+Q(z,t),Q(2*(x*x+5*y*y),a)+Q(z*z,t),4*Q(x*x,a*a)+2*Q(z*z,t*t)


def angle():
    from trimove import misses
    for B,i,b,f,l,h in groups():
        if not i:
            s=Q(1,2)-Q(1,f)-Q(1,l)-Q(1,h)
            L=lcm(4,f,l,h)
            out=[(*t, (0,0,0)) for t in static(5,B,f,l,h)]
        else:
            s=Q(1,2)-Q(1,f)-Q(2,b)
            L=lcm(4,f,b)
            out=[(Q(z,f)+U,Q(z*z,f)+cost,2*Q(z*z,f*f)+U*U,op)
                 for x,y,U,cost,op in misses(5,i,b) for z in val(f,8)]
        n=i+3
        if seq(5)[n][1]!=B:n+=3
        p=min(s/seq(5)[n][0],2/(s*L*L))
        low,high=lower(s),upper(5,s,p)
        for u,cost,vm,op in out:
            q=1-u
            if not low<=q<=high or q*q+vm>1:
                continue
            if any(5*(A+max(0,abs(j*s+q)-2*j*p-2*root(8*p))**2)>z*z for A,(j,z) in zip(op,modes(5))):
                continue
            for N in (8,6):
                W=s*(N-cost)-q*q
                if not square(5*B*W):continue
                yield B,i,b,f,l,h,s,q,W,N,op


def fifth():
    from twoextra import evaluations
    for z in angle():
        B,i,b,f,l,h,s,q,W,N,op=z
        if i:
            yield 0,0,z
            continue
        L=lcm(4,f,l,h)
        for n in range(3,33,3):
            for k,m in evaluations(5,n,B,s,q,W):
                if k%L==0 and (seq(5)[n][0]-2)%L==0:yield n,k,z
        if all(5*max(0,abs(j*s+q)-Q(1,10000))**2<=y*y for j,y in modes(5)):yield -1,0,z




def traces(d,a,b):
    # D=a+b*sqrt(d). Omit the unit pair in the loops.
    m=(2,2,1,1)
    out=set()
    xbounds=[range(int(i==0),isqrt((a//2-2)//w)+1,2) for i,w in enumerate(m)]
    ybounds=[range(0,isqrt((a//(2*d))//w)+1,2) for w in m]
    for t in product(*xbounds):
        if sum(x*y*y for x,y in zip(m,t))!=a//2-2:
            continue
        for y in product(*ybounds):
            if sum(x*z*z for x,z in zip(m,y))!=a//(2*d):
                continue
            if sum(x*w*z for x,w,z in zip(m,t,y))!=b//2:
                continue
            if min(w+z for w,z in zip(t,y))<2:
                continue
            if t[2]<=t[3]:
                out.add((t,y))
    return sorted(out)


def run():
    small=sorted(bounded())
    print('Two shared negative labels, missed four, fields other than five',small)
    assert small==[(8,1,16,0,0,8,8,8),(8,2,32,0,0,8,8,16),
                   (8,2,32,1,8,16,0,0),(8,3,48,1,12,8,0,0),
                   (12,2,24,1,4,12,0,0)]
    # The extra index-three row has D=480+336 sqrt(2)>950.
    # Rotation parity puts Q_0 on the lattice (1/12) Z.
    T,B,C=seq(8)[3]
    assert (T,B,C)==(198,2,10) and 2*336**2>(950-480)**2
    s=Q(C,48)
    lo,hi=lower(s),upper(8,s,Q(1,950))
    assert Q(5,12)<lo<=hi<Q(1,2)
    last=sorted({(n,k,z[:6],z[9]) for n,k,z in fifth()})
    print('Discriminant five',len(groups()),len(list(angle())),last)
    assert last==[(6,80,(1,0,0,8,8,40),6)]
    for field in [(2,32,16),(2,96,64),(3,48,24)]:
        dim=traces(*field)
        print('Fixed multiplicities',field,dim)
        assert dim==([((3,2,2,4),(2,2,2,2))] if field[1]==96 else [])


if __name__=='__main__':
    run()
