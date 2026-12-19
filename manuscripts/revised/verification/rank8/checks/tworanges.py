"""Four shared labels. Determine the two extra rows and vacuum tests.

Notation of the text. In the program c=d, M=B_n and B=12-N.
One candidate x is (c,M,B,h,H,j,k,r,e,s,q,D,w,R).
For rational codegrees h,H use e=D_0 and evaluations j +/- r sqrt(e)
if e>1, otherwise j,k. For a moving pair use e=0 and h,H,j,k,r
stand for b,g,A,l and the list of squared costs on X-Y.
The final five entries are s,Q,A_D,w_D and the shared norm budget.
A record has x and a list of (vacuum index, scale, squared costs).
Index 0 represents n>32 (an outer bound, not a truncation).
"""
from math import isqrt, lcm, gcd
from fractions import Fraction as Q
from functools import cache
from itertools import product
from twoforms import sf, ord2, v2, fundamental, egypt
from twoextra import modes, evaluations, square

eps = Q(1,100000)


def root(x):
    # Upper enclosure. Two extra steps on either side in a floor/ceil
    # calculation are unnecessary since all operations use Fractions.
    return Q(isqrt((x*10**20)//1)+1,10**10)


def tail():
    # H>=10000. Retain J^2/h when estimating J'/H.
    keep=set()
    for c,h,B in product((5,8,12,13,17,20),range(4,21,4),(4,6)):
        a,b=Q(1,h),Q(1,h)+Q(1,10000)
        for j in range(-isqrt(B*h),isqrt(B*h)+1):
            if j%2 or (B==6 and (j-h//2)%4) or (B==4 and j*j>4*(h-4)):
                continue
            r=root((B-j*j*a)/10000)
            q=max(1-j*a-r,2*a)
            if q>1-j*a+r or q>2*b+root((10-B)*b*(1-2*a)):
                continue
            if j*j*a+max(0,j*a-r)**2/(Q(1,2)-a)>B:
                continue
            if any(t*a+q>p*root(Q(1,c))+Q(42,10000)
                   for t,p in modes(c) if t>=0):
                continue
            keep.add((c,h,B,j))
    print("Large H",sorted(keep))
    assert keep=={(8,12,6,6),(8,16,6,8),(8,20,6,10),(8,20,4,8)}
    # Four static denominators.
    H=max(y[-1] for y in egypt(Q(9,20),5,5)
          if y[-1]%4==0 and (square(20*y[-1]) or square(40*y[-1])))
    assert H==8820 and max(y[-2] for y in egypt(Q(9,20),5,5))==840
    # One moving pair. At index one its mass is 2/l.
    for f in range(5,10):
        for g in range(f,51):
            p=Q(1,f)+Q(1,g)
            if p<=Q(22,100):
                continue
            z=Q(9,20)-p
            assert not any(z-Q(1,10000)<=Q(2,l)<z for l in range(1,51))
            if p<=Q(1,4) or f==5:
                continue
            # At larger index T>=34. f,g<12.
            assert g<12
            for x,y in product(range(-3,4),repeat=2):
                if (x!=1 if f%2 else x%2) or (y!=1 if g%2 else y%2):
                    continue
                a=Q(4,5)-Q(x*x,f)-Q(y*y,g)
                u=Q(2,5)-Q(x,f)-Q(y,g)
                W=z*a-max(0,abs(u)-Q(9,1000))**2
                if a>=0 and W>=0:
                    assert 2*(z-Q(1,10000))+u-Q(9,1000)>Q(18,100)+Q(354,1000)*root(W)
    print("Large H, static maximum",H,"moving survivors 0")


def fields():
    for c in range(5,587):
        if not fundamental(c):
            continue
        for x in range(1,20000//isqrt(c)+1):
            t=isqrt(4+c*x*x)
            if t>20000:
                break
            if t*t==4+c*x*x:
                if 1000**2*(t+2)>=45**2*c*(t-2):
                    yield c,(t,sf(t+2))
                break


FT=dict(fields())


@cache
def idx(c):
    t,b=FT[c]
    v=[2,t]
    while len(v)<33:
        v.append(t*v[-1]-v[-2])
    return tuple((i,T,M,isqrt((T+2)//M)) for i,T in enumerate(v)
                 if i and (c<=17 or T<=20000) for M in [b if i%2 else 1])


def ekey(c,M,s):
    # Twice v_2(D) when determined by s and the parity.
    if c in (5,8):
        return 2*(1-v2(s))+(M%2==0)
    return None


@cache
def upper(c,M,h,H):
    t,b=FT[c]
    s=Q(1,h)+Q(1,H)
    G=lcm(4,h,H)
    if s>=Q(1,2) or 1000*s<=45:
        return -1
    if c>17 and M*G*G*s*s>20002:
        return -1
    if c*max(s*s*(t-2)/(t+2),s*s-Q(4,M*G*G))>1:
        return -1
    e=ekey(c,M,s)
    if e is not None and e<2*ord2(G):
        return -1
    p=min(2/(G*G*M*s),s/t)
    return min(v*root(Q(1,c))+2*root(8*p)+a*(2*p-s)
               for a,v in modes(c) if a>=0)


def pairs(c,M,h,H,B,e):
    qmax=upper(c,M,h,H)
    if qmax<=0:
        return
    s=Q(1,h)+Q(1,H)
    if B==6 and (h%4 or H%4 or ord2(h)!=ord2(H)
                 or ekey(c,M,s) not in (None,2*ord2(h))):
        return
    for j in range(-isqrt(B*h),isqrt(B*h)+1):
        if e!=1:
            if 2*j*j>B*h or not 2*s<=1-2*Q(j,h)<=qmax:
                continue
            for r in range(1+isqrt((B*h//2-j*j)//e) if e==c else 1):
                if (j-r*e)%2==0:
                    yield j,j,r
            continue
        if j%2 or (B==6 and (j-h//2)%4) or (B==4 and j*j>4*(h-4)):
            continue
        t=isqrt((B*h-j*j)*H//h)
        lo=max(-t,-((qmax-1+Q(j,h))*H//1))
        hi=min(t,(1-Q(j,h)-2*s)*H//1)
        if h==H:
            lo=max(lo,j)
        for k in range(lo+lo%2,hi+1,2):
            if B==6 and (k-H//2)%4 or B==4 and k*k>4*(H-4):
                continue
            yield j,k,0


def extras():
    for c,(t,b) in FT.items():
        for M,B in product(set((1,b)),(4,6)):
            for h in range(4,45,4):
                y=sf(c*M*h)
                for i in range(isqrt(h//y)+1,1+isqrt(9999//y)):
                    H=y*i*i
                    if 1000*(h+H)<=45*h*H:
                        break
                    if H%4==0:
                        for j,k,r in pairs(c,M,h,H,B,1):
                            yield c,M,B,h,H,j,k,r,1
            a=sf(c*M)
            e=a if a%4==1 else 4*a
            for h in range(6,45,2):
                if e==1 and h%4 or 2*h%e or e>h:
                    continue
                for j,k,r in pairs(c,M,h,h,B,e):
                    yield c,M,B,h,h,j,k,r,e


def rational():
    for c,M,B,h,H,j,k,r,e in extras():
        g=h*H
        s=h+H
        v=j*H+k*h
        q=g-v
        A=j*j*H+k*k*h+2*e*r*r*h
        D=A+(12-B*2)*g
        if v<0 or 2*s>q or A>B*g or (B*g-A)*(g-2*s)<2*v*v:
            continue
        if q*q>s*D or q*q*2+3*v*v+2*(j*H-k*h)**2>2*g*g:
            continue
        w=s*D-q*q
        if isqrt(w*c*M)**2!=w*c*M or (q-2*s)**2>(10-B)*s*(g-2*s):
            continue
        yield (c,M,B,h,H,j,k,r,e,Q(s,g),Q(q,g),Q(D,g),Q(w,g*g),Q(B*g-A,g))


def moving():
    for c in FT:
        for b,T,M,C in idx(c):
            if T>(20000 if c==8 else 1800):
                continue
            L=isqrt((T-2)*M//c)
            assert c*L*L==M*(T-2)
            for g in range(2*C+2,1+1000*C//45,2):
                if c==5 and b%3 or g*g*M%c or g*M*C%c:
                    continue
                if 2*c*C*C*(T-2)>g*g*(T+2):
                    continue
                s=Q(C,g)
                for B in (4,6):
                    if B==6 and ekey(c,M,s) not in (None,2*ord2(g)+(M%2==0)):
                        continue
                    delta=12-2*B
                    E=isqrt(B*g*C*M//c)
                    lo=max(2*s,1-root(B*s*(1-2*s)),Q(1,4))
                    hi=min(1,2*s+root((10-B)*s*(1-2*s)))
                    for a,p in modes(c):
                        if a>=0:
                            hi=min(hi,(p*root(Q(1,c))+2*root(8*s/(T+2)))
                                   *root(Q(T+2,T-2))-a*s)
                    if hi<lo:
                        continue
                    amin=-((hi-1)*g//1)
                    amax=(1-lo)*g//1
                    for l in range(-E+E%2,E+1,2):
                        off=C*((l//2)*c%2)-c*L*l//(2*M)
                        for A in range(amin+(off-amin)%(2*C),amax+1,2*C):
                            if A%2:
                                continue
                            P=A*A*M+c*l*l
                            if P>B*C*g*M or 2*C*A*A*M>(g-2*C)*(B*g*C*M-P):
                                continue
                            W=c*l*l+g*M*(delta*C+2*A-g)
                            if W<0 or isqrt(W*c)**2!=W*c:
                                continue
                            R=[]
                            for a,p in modes(c):
                                v=((a*C-A)**2*(T-2)*M
                                   +4*(a*C-A)*c*L*l+4*c*l*l)
                                if c*v>p*p*g*g*(T+2)*M:
                                    break
                                R.append(Q(v,g*g*(T+2)*M))
                            else:
                                yield (c,M,B,b,g,A,l,tuple(R),0,s,Q(g-A,g),
                                       Q(P,g*C*M)+delta,Q(W,g*g*M),B-Q(P,g*C*M))


def common(x):
    c,M,B,h,H,j,k,r,e,s,q,D,w,R=x
    if e:
        G=lcm(h,H)
        return G,lcm(4,G),lcm(4,G)
    return H*M,lcm(4,H),4


def stationary_tests(x,n,K):
    # Twice the valuation, or None in the unbounded-index test.
    c,M,B,h,H,j,k,r,e,s,q,D,w,R=x
    v=2*ord2(K)+(M%2==0) if n else ekey(c,M,s)
    if v is None:
        return True
    a=2*ord2(h if e else H)+(0 if e else M%2==0)
    b=2*ord2(H)+(0 if e else M%2==0)
    return (a==v)==(b==v) and (B==4 or a==v)


def vacuum(x):
    c,M,B,h,H,j,k,r,e,s,q,D,w,R=x
    G,g,L=common(x)
    if e:
        z=0
        U=(0,)*len(modes(c))
    else:
        T=idx(c)[h-1][1]
        z=s*s*(T-2)/(T+2)
        U=r
    for i,T,A,C in idx(c):
        if not e and i<h or M!=A or C%(g*s) or c*(s*s*(T-2)/(T+2)+z)>1:
            continue
        if e and (T-2)%(2*L):
            continue
        if not stationary_tests(x,i,int(C/s)):
            continue
        for K,Z in evaluations(c,i,A,s,q,w):
            if all(c*(p+u)<=t*t for p,u,(a,t) in zip(U,Z,modes(c))):
                yield i,K,tuple(p+u for p,u in zip(U,Z))
    if c>17 or c*(z+s*s-Q(1,10**7))>1 or not stationary_tests(x,0,0):
        return
    Z=tuple(max(0,abs(q+a*s)-eps)**2+p for p,(a,t) in zip(U,modes(c)))
    if all(c*z0<=t*t for z0,(a,t) in zip(Z,modes(c))):
        yield 0,0,Z


@cache
def records():
    out=[]
    for source in (rational,moving):
        for x in source():
            t=tuple(sorted(set(vacuum(x))))
            if t:
                out.append((x,t))
    return tuple(out)


def run():
    tail()
    for i in [True,False]:
        z=[t for x,t in records() if bool(x[8])==i]
        print("Extra rows",("rational codegrees" if i else "moving pair"),
              len(z),"of which unbounded index",sum(not t[0][0] for t in z))


if __name__=="__main__":
    run()
