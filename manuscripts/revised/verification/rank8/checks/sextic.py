"""Even norm in degree six. Conductor selection and prefix bounds."""

from functools import lru_cache
from itertools import product
from math import gcd, isqrt, lcm, prod
from integral import factors
from octic import R, up, phi, quadratic_lower, rootinv, triples, ROOT2
from oddsextic import disc

S = 2*R//3
r3 = isqrt(3*R*R)+1
# Multipliers on modes of order 2, 3 and 6, including conjugate modes.
W = (((R,2*R,2*R),),
     ((0,2*R,2*r3),(2*R,2*R,2*R),(0,4*R,0)),
     ((3*R,0,0),(R,0,4*R),(R,2*r3,2*R)))
SUB = W+(W[1],W[0])


def trace(d,positive):
    if positive or d==5:
        return S
    return {8:565*R//1000,12:615*R//1000}.get(d,5*R//7)


@lru_cache(None)
def phases(d,b):
    # Exponents of exp(pi i/3), -1 indicates an even conductor.
    c = -1 if not d%2 else 0 if d%8==1 else 3
    if len(factors(b))==1:
        z = (0,) if b!=9 and pow(2,(b-1)//3,b)==1 else (2,)
    else:
        z = (0,2)
    return [(c,h,(c-h)%6 if c>=0 else -1) for h in z]


def modulus(x,y,h):
    return isqrt(x*x+y*y+x*y*(2,1,-1,-2,-1,1)[h%6])+1


@lru_cache(None)
def cost(h,u,r,v,w,positive):
    if positive:
        if h<0:
            return max(v*r,2*w*r)
        return max(modulus(v*r,w*r,h),up(modulus(-v*r,2*w*r,h),2),w*r)
    if h<0:
        return phi((ROOT2+1)*u,0,2*r*max(v,w))
    return phi(u*R,modulus(v*r,w*r,h),max(modulus(v*r,-w*r,h),w*r))


@lru_cache(None)
def rows(shape,j,positive):
    out = []
    for a,v,w in triples(positive):
        weights = [tuple(cost(h,a*j*l,r,v,w,positive) for h,r,l in zip(hs,m,(1,2,2)))
                   for hs in shape for m in SUB[j-1]]
        out.append((a,v,w,weights))
    return out


def estimates(d,b,T,positive,j):
    x,y,z = map(rootinv,(d,b,lcm(d,b)))
    for a,v,w,weights in rows(tuple(phases(d,b)),j,positive):
        loss = max(x*l+y*m+z*n for l,m,n in weights)
        # Minimum of v*t+w*Q for t>=T occurs at T or 3/4.
        r = max(3*R//4,T)
        h = min(v*T+w*max(2*R-2*T,2*T-R),v*r+w*(2*r-R))
        m = ((a*S+h)*j*R-loss)//(6*R)
        if m>0:
            yield m,j*a,v+w,w,quadratic_lower(a+v+w,w,m)


def prodtest(X,h=0):
    y = 0
    z = 1
    for u in X:
        t = max(y+h,u)
        z *= t-y
        y = t
    return z


def bounds(d,b,positive=False):
    T = trace(d,positive)
    n = disc(d,b)*(64 if d%2 else 6)
    tables = []
    cap = T//6
    assert cap**6*n>=R**6
    for j in range(1,6):
        m = list(estimates(d,b,T,positive,j))
        if j==1 and prodtest([0]*5+[T],max((x[-1] for x in m),default=0))*n>R**6:
            return None
        tables.append(m)
    for _ in range(3):
        X = []
        for j,table in enumerate(tables,1):
            t = max((max(base,quadratic_lower(v,w,m-u*cap))
                     for m,u,v,w,base in table),default=0)
            X.append(min(j*T//6,max(t,j*X[-1]//(j-1) if X else 0)))
        X.append(T)
        h = prodtest(X)
        if h*n>R**6:
            return None
        lo,hi = 0,cap
        while hi-lo>1:
            mid = (hi+lo)//2
            if prodtest(X,mid)*n>R**6:
                hi = mid
            else:
                lo = mid
        if hi==cap:
            break
        cap = hi
    return X,cap,(R**6//h if h else None)


def conductors():
    B = [b for b in range(7,1024)
         if all(p%3==1 and v==1 or p==3 and v==2 for p,v in factors(b))]
    for d in range(5,4096):
        if d%4!=1 and (d%4 or d//4%4 not in (2,3)):
            continue
        if any(i>1 for p,i in factors(d if d%4 else d//4)):
            continue
        for b in B:
            m = 1 if d%2 else 2
            h = S-2*rootinv(b)-isqrt(m*R*R//d)-2*isqrt(m*R*R//lcm(d,b))-3
            if h<=0 or h**6*disc(d,b)*(6 if d%2==0 else 64)<=(6*R)**6:
                yield d,b


@lru_cache(None)
def fields():
    A = {}
    for d,b in conductors():
        L = bounds(d,b)
        if L:
            A[d,b] = L,bounds(d,b,True)
    return A


def run():
    L = fields()
    for h,(f,g) in sorted(L.items()):
        print("Sextic",*h, f[2],g[2] if g else 0)
    print("Sextic profiles",len(L),sum(bool(g) for f,g in L.values()))


if __name__=='__main__':
    run()
