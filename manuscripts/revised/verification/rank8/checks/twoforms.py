"""Quadratic four fixed points. Two joint compressions on induction.

Use M (the sum of the two dimension labels), B, B', L and,
in the last test, a further rational label. For the cutoff at
large H a rational diagonal allowance is made only at M.
"""
from math import gcd, lcm, isqrt, prod
from fractions import Fraction as Q
from twosign import fundamental
from integral import factors
from itertools import product
from functools import lru_cache, cache


def positive(a):
    # Symmetric fraction-free elimination, including zero diagonal pivots.
    while a:
        x = a[-1][-1]
        if x<0:
            return False
        if x==0:
            if any(a[-1]):
                return False
            a=[row[:-1] for row in a[:-1]]
        else:
            y=a[-1][:-1]
            a=[[x*u-z*v for u,v in zip(row,y)] for row,z in zip(a,y)]
    return True


def test(L,Y,H,J,v,m,l,D,b,extra=()):
    # D=2 V[B,B], b=2 V[B,L], m=L S[L,L], l=L V[L,L].
    a=L//4
    S=[[L//2-2,L//2,L//2,2],
       [L//2,0,0,a*(1+v)],
       [L//2,0,L//2,a*(1-v)],
       [2,a*(1+v),a*(1-v),m]]
    V=[[2*L-2*Y,0,0,2*Y],
       [0,2*a*D,2*a*(2-D),2*a*b],
       [0,2*a*(2-D),2*a*D,-2*a*b],
       [2*Y,2*a*b,-2*a*b,l]]
    p=[2,1,1,1]
    q=[2,1,2,1]
    if extra:
        # The rational auxiliary label of codegree f. Scale by L*f.
        f,a,n,x,z,w,h,k=extra
        for mat,col in [(S,[Q(2,f),Q(n,4),Q(-n,4),x,Q(h,f)]),
                        (V,[Q(2*a,f),Q(w,2),Q(-w,2),z,Q(k,f)])]:
            col=[L*t0 for t0 in col]
            for row,t0 in zip(mat,col):
                row.append(t0)
            mat.append(col)
            for row in mat:
                for i,value in enumerate(row):
                    assert (value*f)%1==0
                    row[i]=int(value*f)
        L*=f
        p.append(1)
        q.append(0)
    a=range(len(p))
    # P=36 times the projection on the two known fixed vectors.
    P=[[9*p[i]*p[j]+8*q[i]*q[j]-6*(p[i]*q[j]+p[j]*q[i])
        for i in a] for j in a]
    for g,t,u in ((1,-1,0),(1,1,-2),(1,1,2),(3,1,8)):
        z=g+t+u
        mtx=[[36*(t*V[i][j]+u*S[i][j]+(L*g*(1+(i==0)) if i==j else 0))
              -z*L*P[i][j] for i in a] for j in a]
        factor=H or 1000
        for i in a:
            mtx[i][0]*=factor
            mtx[0][i]*=factor
        if H:
            mtx[0][0]+=72*L*(u-t*J)*H
        else:
            # This handles H>=20000, |J/H|<.013, 2/H<=.0001.
            mtx[0][0]+=36*L*27*1000
        if not positive(mtx):
            return False
    return True


@lru_cache(None)
def first(L,Y,v):
    out=[]
    for D,b in [(2,0),(1,0),(1,-1)]:
        a=1-v
        for m in range(-L//2+(a+L//2)%2,L+1,2):
            if m*m+2+2*(L//4)**2*(1+v*v) > L*L//2+L*m//2:
                continue
            for l in range(-L,L+1,2):
                if 2*Y*Y+l*l+b*b*L*L//2>L*L:
                    continue
                out.append((v,m,l,D,b))
    return tuple(out)


def large():
    for L,Y in [(12,8),(16,10),(20,12)]:
        good=[]
        for v in (0,1):
            if v==0 and L!=16:
                continue
            for row in first(L,Y,v):
                if test(L,Y,0,0,*row):
                    good.append(row)
        print("Large H",L,Y,good)
        if L!=16:
            assert not good
        else:
            assert len(good)==4
            for v,m,l,D,b in good:
                assert (v,m,b)==(0,1,0)
                for n in (-1,1):
                    for x in range(-15,16,2):
                        for z in range(-16,17,2):
                            if 2*Y*Y+l*l+z*z>256 or (2*Y+l+z)%4:
                                continue
                            for w in (-1,0,1):
                                if D==2 and w:
                                    continue
                                for h in range(-8,17):
                                    if 2+32+x*x+h*h>128+8*h:
                                        continue
                                    if (2+x+h)%2:
                                        continue
                                    for k in range(-16,17,2):
                                        if (4+z+k)%4:
                                            continue
                                        ext=(16,2,n,Q(x,16),Q(z,16),w,h,k)
                                        assert not test(L,Y,0,0,v,m,l,D,b,ext)


def egypt(a, count, low):
    if count==1:
        if a.numerator==1 and low<=a.denominator:
            yield (a.denominator,)
        return
    for f in range(max(low,1+int(1/a)),1+int(count/a)):
        for rest in egypt(a-Q(1,f),count-1,f):
            yield (f,)+rest


@cache
def unit(D):
    # Fundamental positive norm-one unit, by Pell and reduction at 2.
    s=D if D%4 else D//4
    r=isqrt(s)
    m,a,b=0,1,r
    x,y=0,1
    while True:
        x,y=y,b*y+x
        if y>1 and isqrt((y*y-1)//s)**2*s==y*y-1:
            break
        m=a*b-m
        a=(s-m*m)//a
        b=(r+m)//a
    t=2*y
    if D%8==5:
        z=3
        while z**3-3*z<t:
            z+=1
        if z**3-3*z==t and D*isqrt((z*z-4)//D)**2==z*z-4:
            return z
    return t


def sf(x):
    return prod(p for p,v in factors(x) if v%2)


def ord2(x):
    assert x>0
    return (x&-x).bit_length()-1


def v2(x):
    return ord2(x.numerator)-ord2(x.denominator)


def fields():
    for c in range(5,110):
        if not fundamental(c):
            continue
        t=unit(c)
        b=sf(t+2)
        assert c%b==0
        yield c,t,b


R=10**6


def rootq(n,d=1):
    return isqrt((n*R*R)//d)+1


def base(c,t,b):
    # Q <= high/R and |J/H| <= r/R. All rounding is outward.
    cap=rootq(1,c)
    ab=[(0,cap*(1 if c%2 else 2))]
    if c%8==5:
        ab.extend([(2,2*cap),(4,3*cap)])
    elif c%2==0:
        ab.append((2,2*cap))
    rr=rootq(t+2,c*(t-2))
    if rr<125000:
        return
    for l in range(8,512,4):
        if rr*l<(l//4-1)*R:
            continue
        VL=ord2(l)
        for H in range(6,20000,2):
            # s here is the numerator over H*l.
            den=H*l
            s=den//4+l-H
            if s*R>rr*den:
                continue
            if c in (5,8):
                H2=ord2(H)
                e=1+VL+H2-ord2(s)
                # At 8 and odd dimension index the valuation is e+1/2.
                if not (e>max(VL,H2) or e==VL==H2>2 or
                        c==8 and e==max(VL,H2)):
                    continue
            common=lcm(l,H)
            if c*(s*s*common**2-4*den**2)>den**2*common**2:
                continue
            p=min(den*2*R//(s*common**2)+1,s*R//(den*t)+1,R//4)
            high=min(C+2*a*p+2*rootq(8*p,R)-a*s*R//den for a,C in ab)
            r=rootq(3*(H-4),H*H)
            if high < R-rootq(8,l)-r:
                continue
            Y0=l*(R-high-r)//R
            for Y in range(Y0+(l//2-2-Y0)%4,isqrt(8*l)+1,4):
                if 2*Y*Y>l*l or Y*Y>8*l:
                    continue
                low=max(-isqrt(3*(H-4)),((l-Y)*R-l*high)*H//(l*R))
                for J in range(low+low%2,isqrt(3*(H-4))+1,2):
                    q=den-Y*H-J*l
                    if q*R>high*den or q*q+2*Y*Y*H*H+2*J*J*l*l>den*den:
                        continue
                    if q*q*l>s*den*(8*l-Y*Y):
                        continue
                    z=s*(5*den+l*J*J-H*Y*Y)-q*q
                    if z>=0 and any(isqrt(z*d)**2==z*d for d in (c,c//b)):
                        yield l,H,Y,J


@cache
def forms(L,H,Y,J,v):
    return tuple(row for row in first(L,Y,v) if test(L,Y,H,J,*row))


def admissible(c,L,H,Y,J):
    e=1+ord2(L)+ord2(H)-ord2(L*H//4-H+L)
    for v in (0,1):
        if v==0 and (ord2(L)!=ord2(H) or L%8 or
                     c in (5,8) and e!=ord2(L)):
            continue
        if v==1 and c==5 and e<=max(ord2(H),ord2(L)):
            continue
        yield from forms(L,H,Y,J,v)


@cache
def records():
    out=[]
    count=0
    for c,t,b in fields():
        for terms in base(c,t,b):
            count+=1
            poss=tuple(admissible(c,*terms))
            if poss:
                out.append(((c,*terms),poss))
    return count,tuple(out)


def run():
    large()
    top=max(max(v) for v in egypt(Q(1,4),4,5)
            if all(ord2(x)<=4 for x in v) and
            sum(ord2(x)==4 for x in v)>=2 and ord2(max(v))==4)
    print("Largest possible final denominator of valuation four",top)
    assert top<20000
    count,out=records()
    print("One extra label before and after the four forms",count,len(out))
    print("Discriminants",sorted({x[0] for x,row in out}))


if __name__=="__main__":
    run()
