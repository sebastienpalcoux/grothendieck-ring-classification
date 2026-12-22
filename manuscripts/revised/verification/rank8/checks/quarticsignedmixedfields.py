"""Possible conductors at s < t with signed complement of degree at most two."""
from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from math import gcd, isqrt
from quartic import conductors
from quartic_field import quadratic_disc, Field
from quarticsignedfinite import LIMITS, cases, ok
from quarticsignedgrid import I, S, polynomials, sf

def regs():
 ds=defaultdict(list);bi=set()
 opts=defaultdict(set)
 for A,B,C,D,roots in polynomials():
    u=roots[0];V=A*A-4*(B-u);W=u*u-4*D
    if len(roots)>1:
        bi.add(tuple(sorted(quadratic_disc(sf(A*A-4*(B-r))) for r in roots)))
        continue
    d=quadratic_disc(sf(V or W))
    R=(B-u)**2-4*(A*C-4*D-u*(B-u))
    # (u-v)(u-w)=u²−u(B−u)+ AC−4D−u(B−u)
    Z=u*u-2*u*(B-u)+A*C-4*D
    L=R*Z*Z
    ds[d].append((A,B,C,D,u,L,R))
 for d,b,c in conductors(4096):
    if b==c and d in ds:
        for A,B,C,D,u,L,R in ds[d]:
            if R*d>=b*b and L%(d*b*b)==0:opts[d,b].add((A,B,C,D,u))
 return bi,opts

def faithful(d,g,pol,c):
    A,B,C,D,u=pol
    V,W=A*A-4*(B-u),u*u-4*D
    H=A*A-2*(B+u)
    for sign in (1,-1) if V else (0,):
        G=I(V).root()*sign
        L=G*(A*u-2*C)/V if V else -I(W).root()
        a=((A+G)*(A+G)/4-2*(u+L)).root()
        b=((A-G)*(A-G)/4-2*(u-L)).root()
        if (G-a+b).l>0:continue
        alpha=[(A+G-2*a)/4,(A-G-2*b)/4,(A+G+2*a)/4,(A-G+2*b)/4]
        for n in range(isqrt(H*gcd(g,4)//g)+1):
            for m in range(1,isqrt(H*gcd(g,4)//g-n*n)+1):
                # q2-q0=x>=0, q1-q3=z>=0
                # b z - a x = n, a z + b x = m
                x=(b*m-a*n)/H
                z=(a*m+b*n)/H
                if x.h<0 or (x+z).l>=S:continue
                c['norm']+=1
                # tr((q-jq) Y)
                def check(Y):
                    return (x*(Y[2]-Y[0])+z*(Y[1]-Y[3])).integer()
                if not all(check([alpha[(h+k)%4]*alpha[(h+l)%4] for h in range(4)]) for k,l in combinations_with_replacement(range(4),2)):continue
                c['poly']+=1
                if max(0,(alpha[2]*x).l)**2*g>gcd(g,2)*S*S:continue
                c['p']+=1
                # t-s=-(A-4)q0+(2-alpha[1]-alpha[3])(q3-q0) + x(1-α2)+z(1-α1)
                if 2*(x*(1-alpha[2])+z*(1-alpha[1])).h+max(0,(2-alpha[1]-alpha[3]).h)<=0:continue
                c['ts']+=1
                if not possible(g,d,x,z,alpha):continue
                c['grid']+=1
                yield pol,sign,n,m
def possible(g,d,x,z,alpha):
    # grid 1/200
    L=10**8
    def lo(x):return x.l//(S//L)
    def hi(x):return -((-x.h)//(S//L))
    a,b,c,e=map(lo,alpha)
    X,Z=lo(x),lo(z)
    assert min(a,b,c,e)>=0 and hi(x)-X<=2 and hi(z)-Z<=2
    W=hi(x)+hi(z)
    Q=isqrt(gcd(d,4)*L*L//d)+1
    P=isqrt(gcd(d,2)*L*L//d)+1
    for i in range(50):
        u=i*(L//200);U=u+L//200
        R0=max(0,L//4-4*U-W)
        for j in range(R0//(L//100),101):
            y=j*(L//200);Y=y+L//200
            t=4*u+2*y+X+Z
            if t>=L:break
            T=4*U+2*Y+W
            if T<L//4 or (U+X+2)*1000<14*t or (U+Y)*1000<14*t:continue
            if 2*y+Z-X-3>Q or X-Z-2*Y-3>Q:continue
            v=a*u+c*(u+X)
            h=b*(u+y+Z)+e*(u+y)
            if v+h>=T*L:continue
            if v*2>(P+T)*L or h*2>(P+T)*L:continue
            return True
    return False

def fields():
    for d,b,c in conductors(1300):
        if not list(cases((d,b,c))):continue
        if b==c:
            if b>=LIMITS.get(d,144):continue
        else:
            if b>={5:1300,8:640,12:320}.get(d,220):continue
        yield Field((d,b,c))
        if (d,b)==(40,80):yield Field((d,b,c),True)


def supplemented():
    for d in (5,8,12,13,17,24,28,40,44,56,60):
        assert not ok(d, {5:1300,8:640,12:320}.get(d,220), False)
        if d in (5,8,13,17,40):
            assert not ok(d, LIMITS.get(d,144))
    bi,candidates = regs()
    c=Counter()
    base=sorted(fields(),key=lambda K:(K.ds[1],K.ds[0]))
    known={K.ds for K in base}
    for (d,g),rows in candidates.items():
        for poly in sorted(rows):
            for _ in faithful(d,g,poly,c):
                assert (d,g,g) in known
                assert d not in (40,65)
    extra=[Field(ds) for ds in sorted(bi-known)]
    print('Quartic and quadratic signed lengths, cyclic tests',
          sum(map(len,candidates.values())),*(c[k] for k in ('norm','poly','p','ts','grid')))
    print('Biquadratic polynomial fields, principal and additional field lists',
          len(bi),len(base),len(extra))
    return base,extra

if __name__ == '__main__':
    supplemented()
