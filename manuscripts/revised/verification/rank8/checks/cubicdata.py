"""Exact modular matrices for the rank-eight ring B27.

Coordinates are in 1,z,...,z^5, z = exp(2 pi i/7). The calculation is
self-contained. A split prime suggests an integral matrix, subsequently
certified using the full defining equations in characteristic zero.
"""
import json
from pathlib import Path
from functools import lru_cache
from itertools import combinations_with_replacement, permutations
from math import comb

from cubiccenter import K, positions, log, orbit, add, scale, sub, coefficient

FILE = Path(__file__).resolve().parents[1]/'B2-center.json'

L = tuple(positions())
n = len(L)
I = range(n)
one = (1,0,0,0,0,0)
zero = (0,)*6


def z(i):
    return (-1,)*6 if i%7==6 else tuple(int(i%7==j) for j in range(6))


def total(v):
    return tuple(map(sum,zip(*v)))


@lru_cache(None)
def mul(a,b):
    v = [0]*7
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                v[(i+j)%7] += x*y
    return tuple(t-v[6] for t in v[:6])


def conjugate(x):
    return total(scale(a,z(-i)) for i,a in enumerate(x))


def field(q):
    r = add(z(2),z(-2))
    return total(scale(a,t) for a,t in zip(q,(one,r,mul(r,r))))


def ratio(a,d):
    assert all(x%d==0 for x in a)
    return tuple(x//d for x in a)


def twist(k,r):
    _,_,e,j,_,_,_ = L[k]
    return scale((-1)**((e*r)%2),z(r*j))


def unit(i):
    return tuple(scale(56*(k==i),one) for k in I)


gauss = total(scale(1 if j in (1,2,4) else -1,z(j)) for j in range(1,7))
assert mul(gauss,gauss)==scale(-7,one)


def initial(i,k):
    _,q,e,j,h,g,B = L[k]
    if i<3:
        return field(orbit(q)[i])
    if i<5:
        return scale(4,add(scale(h,one),scale((1 if i==3 else -1)*g,gauss)))
    return scale(7*B[i-5],one)


def translated(i,r):
    if i<3:
        return (i+log(r))%3
    if i<5 and pow(r,3,7)!=1:
        return 7-i
    return i


def local7(i,k):
    # 56 S_7 at a Perron label.
    _,q,e,j,h,g,B = L[k]
    if e:
        return zero
    a = scale(8*(7*(k<5)-h),one)
    b = sub(scale(K.tr(q),one),scale(3,initial(i,k)))
    return ratio(add(a,scale(2,b)),3)


def equations():
    # S times first column equals second column in every pair.
    C = [tuple(initial(i,k) for k in I) for i in range(8)]
    for i,v in enumerate(C):
        yield unit(i),v
        yield v,unit(7-i if i in (3,4) else i)
        for a in range(1,14):
            if a==7:
                continue
            left = tuple(mul(twist(k,a),v[k]) for k in I)
            if a%2:
                r = pow(a,-1,14)
                y = C[translated(i,r)]
            elif i>=5:
                yield left,unit(i)
                continue
            else:
                r = pow(a,-1,7)
                t = translated(i,r)
                y = C[t] if i>=3 else tuple(local7(t,k) for k in I)
                # T_7 projection removes the minus sign.
                if r%2:
                    r += 7
            yield left,tuple(mul(twist(k,-r),y[k]) for k in I)


def complement():
    for i in range(10,13):
        u = tuple(sub(x,y) for x,y in zip(unit(i),unit(13)))
        yield u,u
    u = tuple(scale(56*k,one) for k in [0]*14+[1,1,1,-3]+[0]*24)
    yield u,tuple(scale(-1,x) for x in u)


def modreconstruct(eq,p=1009):
    # Try all embeddings over one split prime. Independent verification
    # over the integers below makes the size of the prime immaterial.
    roots = [j for j in range(2,p) if pow(j,7,p)==1]
    assert len(roots)==6
    images = []
    for r in roots:
        powers = [pow(r,i,p) for i in range(6)]

        @lru_cache(None)
        def red(v):
            return sum(x*y for x,y in zip(v,powers))%p

        basis = {}
        for j,(a,b) in enumerate(eq):
            if j==len(eq)-4:
                assert len(basis)==38
            w = [red(x) for x in a]+[56*red(x)%p for x in b]
            for k in I:
                if not w[k]:
                    continue
                if k in basis:
                    w = [(x-w[k]*y)%p for x,y in zip(w,basis[k])]
                else:
                    h = pow(w[k],-1,p)
                    basis[k] = [x*h%p for x in w]
                    break
            else:
                assert not any(w)
        assert len(basis)==42
        for k in reversed(I):
            for j in range(k):
                if basis[j][k]:
                    basis[j] = [(x-basis[j][k]*y)%p for x,y in zip(basis[j],basis[k])]
        images.append([basis[i][n:] for i in I])

    def lift(i,j):
        terms = [a[i][j] for a in images]
        # Fourier inversion, subtracting the coefficient of degree six.
        answer = []
        for k in range(6):
            x = sum(b*(pow(r,-k,p)-r) for b,r in zip(terms,roots))
            answer.append((x*pow(7,-1,p)+p//2)%p-p//2)
        return tuple(answer)
    return [[lift(i,j) for i in I] for j in I]


def matrices():
    eq = list(equations())+list(complement())
    M = modreconstruct(eq)
    for row,i in zip(M,I):
        assert row==[M[k][i] for k in I]
        for a,b in eq:
            assert total(mul(x,y) for x,y in zip(row,a))==scale(56,b[i])
    assert M[17][17]==scale(-35,one)
    assert M[0]==[field(q) for name,q,e,j,h,g,b in L]
    return M


def verify(M):
    dual = {}
    for i,a in enumerate(M):
        dual[i] = M.index([conjugate(x) for x in a])
        assert L[dual[i]][2:4]==L[i][2:4]
        for b,j in zip(M,I):
            assert total(mul(x,conjugate(y)) for x,y in zip(a,b))==scale(56**2*(i==j),one)
            assert total(mul(mul(x,y),twist(k,1)) for k,(x,y) in enumerate(zip(a,b)))==\
                scale(56,mul(mul(M[i][j],twist(i,-1)),twist(j,-1)))

    # Symmetric Verlinde numbers before dualizing the output index.
    factors = [field(ratio(scale(56,K.adjoint(q)),K.norm(q))) for _,q,*_ in L]
    assert all(mul(x,y)==scale(56,one) for x,y in zip(M[0],factors))
    scaled = [[mul(x,h) for x,h in zip(row,factors)] for row in M]
    maximum = 0
    N = [[[-1]*n for _ in I] for _ in I]
    for a,b in combinations_with_replacement(I,2):
        v = tuple(mul(x,y) for x,y in zip(scaled[a],M[b]))
        for k in range(b,n):
            c = total(mul(x,y) for x,y in zip(v,M[k]))
            assert not any(c[1:]) and c[0]>=0 and c[0]%56**3==0
            for x,y,t in permutations((a,b,k)):
                N[x][y][dual[t]] = c[0]//56**3
            maximum = max(maximum,c[0]//56**3)
    assert min(t for row in N for v in row for t in v)>=0
    return [dual[i] for i in I],maximum,N


def label(s):
    if s[0] in ('B','W'):
        return s[0]+str(1+int(s[1:]))
    if s[0] in ('A','X','C') and s[-1]=='1':
        return s[:-2]+'-' if s[-2]=='-' else s[:-1]+'+'
    return s


def record(M,dual,N):
    table = json.loads(FILE.with_name("rank8-rings.json").read_text(encoding="utf8"))
    number, = (row['number'] for row in table['realized'] if row['key']=="cubic-pair")
    return dict(ring="cubic-pair", number=str(number), status="Positive center of B27. B2 is the earlier name.",
        basis="1,z,z^2,z^3,z^4,z^5 with z=exp(2*pi*i/7)",
        convention="S56=56*S, T[i]=exp(2*pi*i*T14[i]/14), N[i][j][k]=[i*j:k]",
        labels=[label(s) for s,*_ in L], dual=dual,
        S56=[[list(x) for x in row] for row in M],
        T14=[(7*e+2*j)%14 for _,_,e,j,*_ in L],
        F=[list(ratio(coefficient(q,h,g,b),56)) for _,q,e,j,h,g,b in L],
        N=N)


def export():
    M = matrices()
    dual,_,N = verify(M)
    a = record(M,dual,N)
    FILE.write_text(json.dumps(a,separators=(',',':'))+'\n', encoding='utf8')


def run():
    M = matrices()
    print("Cubic center: rank 38 on 42 coordinates, verified integral 56 S")
    dual,maximum,N = verify(M)
    a = record(M,dual,N)
    assert len(set(a['labels']))==42
    assert a==json.loads(FILE.read_text(encoding='utf8'))
    sd = sum(i==dual[i] for i in I)
    print("Cubic data:",sd,"self-duals,",comb(44,3),"Verlinde coefficients, maximum",maximum)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
