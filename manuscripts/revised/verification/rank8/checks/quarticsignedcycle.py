"""Cyclic-generator case for the quartic signed dimension orbit.

The interval part uses a grid of 10^-12, with 10^-7 additional slack
in the bounds involving the discarded pair and 10^-7 for the final
indicator estimate. The remaining calculations use exact arithmetic.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import isqrt
from quartic_field import Field
from quarticdouble import init, atmost, scale

R = 10**12
E = 10**5
L = R//1000

def root(n):
    return isqrt(n*R)

def mul(a, b):
    return a*b//R

def sq(a):
    return mul(a,a)

def div(a,b):
    return a*R//b

def coarse(b,t,T,z,Z):
    # Lower case for lower endpoints, upper case for upper endpoints.
    y, Y = t-Z-1, T-z
    D = t-2*Z
    # Reject only if even the upper endpoints of both factors are too small.
    if (T-2*z)*(R+2*T)<(t-1)*R:
        return
    assert y > R//10 and D>0
    q = root((sq(t)+sq(D))//2)
    Q = max(R-2*T, 2*t-R, 0)
    # A bounds both the ordinary squared norm and w^2+(J-k)^2.
    A = (2*R-mul(root(b*R), q+div(Q,root(2*R)+1)))//b+E
    if A<0:
        return
    if b==20:
        H = R//5+E
        if sq(D)>H:
            return
    else:
        H = (2*R-mul(root(8*R),D))//8+E
        if H<0:
            return
    w, W = max(0,(t-root(H))//2-E), root(A)+1
    if w>W:
        return
    return y,Y,w,W,A,H,q,Q

def caps(w,W,A,t,T):
    h = root(A-sq(w))+2
    return max(0,(t-W-h)//2-E), min(T,(T-w+h)//2+E)

def common(n,t,T,z,Z,y,Y,w,W,A):
    k,K = caps(w,W,A,t,T)
    low,B = div(w,Y),div(W,y)+1
    # t+h between B(t+n)-epsilon and B(2t+n-tB).
    if mul(B,2*T+n*R-mul(t,low))<t-E:
        return
    if k*y>(T+n*R)*Z+E*R:
        return
    if z*(t+n*R-K-mul(Z,B))>Y*K+E*R:
        return
    return low,B,k,K

def first_stage():
    for b in (16,20):
        for t in range(R//4,3*R//4,L):
            T = t+L
            for z in range(0,T//3+L,L):
                Z = z+L
                s = coarse(b,t,T,z,Z)
                if not s:
                    continue
                y,Y,w,W,A,H,q,Q = s
                k,K = caps(w,W,A,t,T)
                if Y*K<z*(t+R-K-Z-E)-E*R:
                    continue
                assert z>R//100000
                N = (K*Y//z+K+Z-t+E)//R
                for n in range(1,N+1):
                    if not common(n,t,T,z,Z,y,Y,w,W,A):
                        continue
                    for j in range(w,W+1,L):
                        v = min(W,j+L)
                        l = common(n,t,T,z,Z,y,Y,j,v,A)
                        if l:
                            yield b,t,T,z,Z,y,Y,j,v,A,H,q,Q,n,l

def second_stage(row):
    b,t,T,z,Z,y,Y,w,W,A,H,q,Q,n,(low,B,k,K) = row
    assert b==16 and n in (1,2)
    assert 452*L<=t<=T<=506*L
    assert (57*L<=z<=Z<=80*L if n==1 else 32*L<=z<=Z<=50*L)
    assert 64*L<=w<=W<=127*L and k>=150*L and B<340*L
    assert mul(B,2*T+n*R)-t<R
    # Bound the minimum ordinary reciprocal on a quartic second orbit.
    rad = H-sq(t-2*W)+E
    assert rad>=0
    assert R-T-root(rad)-2*root(A-sq(w))-4>R//25
    assert t-W-K-E>R//20
    # The quadratic unit is at least one, and a is at most B^2 + epsilon.
    r = div(Z,y)+1
    a = sq(B)+E
    J = T-w-k
    if z*(t+n*R-mul(r,J)-mul(Z,a)-E)>Y*K:
        return
    if mul(B,T+n*R+J)+mul(a,K)+E<t:
        return
    # Another pass through the bound for k, then the full faithful mode.
    k = max(k,div(mul(z,t+n*R-mul(r,J)-mul(Z,a)-E),Y)-2)
    K = min(K,div(mul(Z,T+n*R)+E,y)+2)
    if k>K or mul(B,T+n*R+(T-k-w))+mul(a,K)+E<t:
        return
    if mul(low,t+n*R+mul(R-r,t-W-K-E))>T+E:
        return
    P = sq(w)+sq(max(0,2*k+w-T,t-W-2*K-E))
    high = R//2-4*P-q+E
    if high<0:
        return
    Qmax = mul(high,root(2*R)+1)+2
    if Qmax<Q:
        return
    return t,T,z,Z,w,W,q,Qmax,Qmax+2*T-R,n

def full_degree():
    K = Field((8,16,16))
    for w,n in init(K,8*2000**3,2000,2000):
        if len(set(K.orbit(w)))<4:
            continue
        tr = F(K.adjugate(w)[0],4*n)
        for k in range(1,int(tr*1000/505)+1):
            if 505<=1000*tr/k<=533 and n*k**4%K.disc==0:
                if atmost(K,scale(w,k),2000):
                    yield w,k

# A quadratic entry is (a,b) for a + b sqrt(2), counted with its conjugate.
def pairs():
    for b in range(1,2001):
        for d in (1,2):
            a = isqrt(2*b*b+d)
            if a*a-2*b*b!=d:
                continue
            for k in range(1,2000//a+1):
                if (2000-k*a)**2<2*(k*b)**2:
                    break
                if 5<=F(k*d,a)<=20:
                    yield k*a,k*b

@cache
def mean(r):
    a,b = r
    return F(a,a*a-2*b*b)

def spectra():
    ps = list(pairs())
    for i,p in enumerate(ps+[None]):
        def fill(row,rem,s0):
            m = 4-len(row)
            if rem<467 or s0+467**2>533000:
                return
            if not m:
                if rem<=495 and s0+rem*rem<=533000:
                    yield row,rem/1000,(s0+rem*rem)/10**6
                return
            low = max(4,row[-1][0]) if row and row[-1][1]==0 else 4
            for f in range(low,101):
                if rem-F(1000*m,f)>495:
                    break
                yield from fill(row+((f,0),),rem-F(1000,f),s0+F(4000000,f*f))
        def start(row):
            u = [1000*mean(e) for e in row]
            yield from fill(row,F(1000)-sum(u),4*sum(a*a for a in u))
        if p is None:
            yield from start(())
        else:
            yield from start((p,p))
            for e in ps[i:]:
                yield from start((p,p,e,e))

@cache
def entries(r,m):
    # The tuple is the total moment, and the rational coefficients of
    # sqrt(2) in the averaged reciprocal and averaged indicator moment.
    a,b = r
    v = a*a-2*b*b
    if not b:
        vals = [m] if a%2 else range(-m*a,m*a+1,2)
        return [(F(k,a), F(0), F(0)) for k in vals
                if 25*(2*k+4*m-m*a)**2<=m*a*a]
    out = []
    X,Y = isqrt(4*m*a),isqrt(2*m*a)
    for x in range(-X,X+1):
        if (2*x-m*a)%4 or (m*b)%4:
            continue
        for y in range(-Y,Y+1):
            c = F(2*(a*x-2*b*y),v)
            if (2*c+4*m*mean(r)-m)**2>F(m,25):
                continue
            P,G = F(-b,v),F(2*(a*y-b*x),m*v)
            if 8*m*(P+G)**2<=F(48,100)**2:
                out.append((c,P,G))
    return out

def short():
    count = Counter()
    for row,t,S0 in spectra():
        count['spectra']+=1
        g = tuple(Counter(row).items())
        for vals in product(*(entries(r,m) for r,m in g)):
            Q = 1-sum(c for c,p,h in vals)
            if max(1-2*t,2*S0-1)>Q or Q>min(F(66,1000),F(101,100)-2*t):
                continue
            count['moments']+=1
            if Q**2+4*sum(c*c/m for (c,p,h),(r,m) in zip(vals,g))>1:
                continue
            if sum((2*c+4*m*mean(r)-m)**2/m for (c,p,h),(r,m) in zip(vals,g))>4*(Q+2*t-1):
                continue
            if 8*sum(m*(p+h)**2 for (c,p,h),(r,m) in zip(vals,g))>F(48,100)**2:
                continue
            count['last']+=1
            if 8*sum(m*(p*p+h*h) for (c,p,h),(r,m) in zip(vals,g))<=(
                    F(1,2)-2*(t-F(172,1000))**2-(t-F(86,1000))**2+F(1,10**7)):
                raise AssertionError((row,t,vals))
    return tuple(count[j] for j in ('spectra','moments','last'))

def run():
    n1 = n2 = 0
    for row in first_stage():
        n1+=1
        x = second_stage(row)
        if x:
            n2+=1
            t,T,z,Z,w,W,q,Q,V,n = x
            assert n==2 and 467*L<=t<=T<=495*L
            assert 34*L<=z<=Z<=43*L and 73*L<w<=W<86*L
            assert q>431*L and Q<66*L and V<10*L
    assert (n1,n2)==(6753,355)
    print('Cyclic signed pair, scalar ranges',n1,n2)
    assert not list(full_degree())
    counts = short()
    assert counts==(609,7,4)
    print('  shorter supplementary spectra',counts)

if __name__=='__main__':
    run()
