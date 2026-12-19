"""Higher discriminant, one supplementary pair in the signed order."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement
from math import gcd, isqrt, lcm, prod
from highpu import fundamental as is_disc
from integral import divisors, factors
from puquadratic import fundamental_discriminant, fundamental, info, sf
from signedhigh import trace_gcd


def low_mass():
    # f=7 or even and at most 52.
    vals = sorted([7] + list(range(4,53,2)))
    values = []
    for fs in combinations_with_replacement(vals,4):
        x = 1-sum(F(1,f) for f in fs)
        if 0 < x <= F(1,2):
            values.append(lcm(*fs)**2/(x-F(1,10**6)))
    assert max(values) < 5000**2
    return len(values)


divs = lru_cache(10000)(divisors)


def scales(K, step, low, high):
    # k is a multiple of step and divides K. Look at either k or K/k.
    a, b = (K+high-1)//high, K//low
    if a > b:
        return
    h, v = (low+step-1)//step, high//step
    if h > v:
        return
    G = K//step
    if b-a < min(128, v-h):
        for d in range(a,b+1):
            if G % d == 0:
                yield K//d
    elif v-h < 128:
        for d in range(h,v+1):
            if G % d == 0:
                yield step*d
    else:
        for d in divs(G):
            if h <= d <= v:
                yield step*d


class Field:
    def __init__(self,c):
        self.c = c
        v = fundamental(c)
        T = [2,v]
        while T[-1] < 10**159:
            T.append(v*T[-1]-T[-2])
        self.T = T
        b = info(v,c)[2]
        B = self.B = [b if i%2 else 1 for i in range(len(T))]
        C = self.C = [isqrt((t+2)//bi) for t,bi in zip(T,B)]
        self.M = [(t-2)*z for t,z in zip(T,C)]
        # Necessary multiplier for c dividing both trace and norm.
        self.H = [lcm(c//gcd(c,z*d), *[p**((v+1-(d%p==0))//2)
                  for p,v in factors(c)]) for d,z in zip(B,C)]

    def parameters(self):
        c, T, C, B = self.c, self.T, self.C, self.B
        for gap in range(1,len(T)):
            v = T[gap]
            if v > 4*10**11:
                break
            for parity in (0,1):
                be,bn = B[parity],B[(parity+gap)%2]
                step = bn//gcd(bn,be)
                for q in range(step, isqrt(600000*bn//be)+1, step):
                    a = q*q*be//bn
                    d = a*(v-2)
                    if a*a+1 >= a*v or d >= 4*10**11:
                        break
                    for e in range(parity,len(T)-gap,2):
                        n = e+gap
                        if n < 2:
                            continue
                        U, upper = q*C[n], 10**6*C[e]
                        if 4*d**4 <= 3*U:
                            break
                        if upper <= 3*U or c*q*q*(T[n]-2) >= gcd(c,2)*bn*upper**2:
                            continue
                        gs = trace_gcd(d,T[e],be,C[e])
                        if 4*d*d*gs*gs > 3*U:
                            yield n,e,q,d,gs

    def bases(self):
        c,T,C,B,H,M = self.c,self.T,self.C,self.B,self.H,self.M
        c2, c4 = gcd(c,2), gcd(c,4)
        for n,e,q,d,gs in self.parameters():
            U = q*C[n]
            upper = 10**6*C[e]
            O = c*q*q*(T[n]-2)//B[n]
            for j in range(n-1,0,-1):
                if C[e]+gs*(C[j]-1) < U:
                    if T[j]+2 < (1+(U-C[e])//gs)**2:
                        break
                    continue
                lo = (U-C[e]-1)//(C[j]-1)+1
                hi = (upper//2-C[e])//C[j]
                K0 = abs(gs*(T[e]-T[j]))
                if lo > hi or 0 < K0 <= 3*U:
                    continue
                for l in divs(gs):
                    if l < lo:
                        continue
                    if l > hi:
                        break
                    if l*B[e] % B[j]:
                        continue
                    m = l*l*B[e]//B[j]
                    if m == 1:
                        continue
                    A = C[e]+l*C[j]
                    K = gcd(K0, 4*d*d*(m-1)//B[e], M[e]+l*M[j])
                    if K <= max(3*U, 2*A):
                        continue
                    step = lcm(H[e], l*H[j], q*H[n], q*(2 if B[n]%2 else 1))
                    if K % step:
                        continue
                    V = c*l*l*(T[j]-2)//B[j] + c*(T[e]-2)//B[e]
                    low = max(2*A+1,3*U+1,isqrt((O-1)//c2)+1,
                              isqrt((V-1)//c4)+1,isqrt((2*O+V-1)//4)+1)
                    high = min(20*A,upper-1,K)
                    if high < low:
                        continue
                    for k in scales(K,step,low,high):
                        if pow(B[n]*(k//q), k.bit_length(), k):
                            continue
                        yield n,e,j,q,l,k,A


def statics(k, A):
    # k times the remaining mass, a sum of four divisors of k.
    a = k-A
    for f in range(4,4*k//a+1):
        if k % f:
            continue
        b = a-k//f
        for g in range(f,3*k//b+1):
            if k % g:
                continue
            r = b-k//g
            for h in range(g,2*k//r+1):
                if k % h:
                    continue
                s = r-k//h
                if s > 0 and k % s == 0 and k//s >= h:
                    yield (f,g,h,k//s)


def records(field, counts):
    for n,e,j,q,l,k,A in field.bases():
        counts["scales"] += 1
        for fs in statics(k,A):
            yield (field.c,n,e,j,q,l,k,*fs)

def determinant(field,e,j,fs):
    # f=4 and f=5 are the only possible multiplicities above two in
    # the lists. In odd degree three the discriminant class is trivial.
    ds = [1]
    for f, r in Counter(fs).items():
        if r > 1:
            assert r <= 3 and f <= 100
            ds += [x*abs(d) for x in ds for d in range(-f,f+1)
                   if abs(d)>1 and is_disc(d) and (2*f)%d == 0]
    v = field.B[e]*field.B[j]*prod(fs)
    return any(sf(v*d) == 1 for d in ds)


def root(r, up=True):
    assert r >= 0
    a = 10**9
    return F(isqrt(int(a*a*r))+int(up),a)


def indicator(field,n,e,j,q,l,k,fs):
    c,T,C,B = field.c,field.T,field.C,field.B
    t,w = F(C[e],k),F(l*C[j],k)
    cap = 4*(3*t+root(7*t*(1-t)))
    if c%2:
        eps = root(F(1,c))
    else:
        O = F(q*q*(T[n]-2),B[n]*k*k)
        eps = root(F(4,c)-2*O)-root(F(l*l*(T[j]-2),B[j]*k*k),False)
    U = eps+2*root(F(8*l*C[j],k*T[j]))
    D = max(0,1-2*w-U)**2
    if D > cap:
        return False
    b = cap/4-2*t+U
    for f in fs:
        if f==4 and D+F(1,2) > cap:
            continue
        b += F(1,f) if f%2 else min(root(F(1,2)),root(F(8,f)))
    return b >= 1


def finish(data):
    z = Counter()
    out = []
    for c,n,e,j,q,l,k,*fs in data:
        field = Field(c)
        if field.T[1]%2 and n%3 and not e%3 and not j%3:
            continue
        z["dyadic"] += 1
        if not determinant(field,e,j,fs):
            continue
        z["det"] += 1
        if not indicator(field,n,e,j,q,l,k,fs):
            continue
        out.append((c,n,e,j,q,l,k,*fs))
    return z["dyadic"],z["det"],out


def run():
    print("One signed pair in high discriminant, short denominator lists",low_mass())
    data = []
    z = Counter()
    for c in range(13,2001):
        if fundamental_discriminant(c) and fundamental(c)<=4*10**11:
            data.extend(records(Field(c),z))
    print("  scales, signed spectra",z["scales"],len(data))
    counts = finish(data)
    print("  after dyadic, determinant, indicators", *counts)


if __name__ == "__main__":
    run()
