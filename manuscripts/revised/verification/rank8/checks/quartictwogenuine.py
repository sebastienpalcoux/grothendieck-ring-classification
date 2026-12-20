"""Two genuine quadratic pairs. Exact projection tests and spectral bounds."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import isqrt, prod
from quarticbigpole import iw, quadratic_rays
from quarticfour import TWO, H2, ds, cyclic, high, oddpart, ordp, root
from quarticlarger import indices, parts

CAP = 2000
EPS = F(1, 10**7)
DIRS = [(2, 1), *(t for t in TWO if t != (2, 1)), (2, -1)]


def short(d):
    for v, X, Y, r in quadratic_rays(d, CAP, 1):
        if not Y:
            continue
        for m in range(1, 1+min(2*CAP//X, 100*X//(3*v))):
            T, U, N = m*X, m*Y, m*m*v
            if (2*CAP-T)**2 < d*U*U or 4*T > 3*N:
                continue
            if 2*d*d*U*U > N*N or T % d or T < 2*d or N % d:
                continue
            if d % 2:
                if (U-T//d) % 2 or (T-2*U+T//d) % 4:
                    continue
            elif T % 4 or U % 2:
                continue
            yield v, X, Y, m


@cache
def allowed(p, i, k, v):
    d, e = p[i][0], p[k][0]
    for u in parts(e):
        if cyclic(p) % oddpart(d*e*v*u):
            continue
        if ordp(prod(ds(p))*d*e*v*u) % 2 and any(t % 2 for t in ds(p)):
            continue
        return True
    return False


@cache
def modified(p, i, k, l, n):
    weights = [F(3, 2) if j == k else F(1) for j in range(3)]
    cost = EPS + sum(root(weights[j]*H2(c, l, n))
                     for j,c in enumerate(p) if j != i)
    return cost, weights[i], H2(p[i], l, n)


def passes(p, i, k, x, y, w, t, E):
    d = p[i][0]
    for l, n in DIRS:
        cost, weight, h = modified(p, i, k, l, n)
        h -= 2*d*(l*w+n*t)**2
        if h < 0:
            return False
        cost += root(weight*h)+F(2*l, CAP)+2*abs(n)*root((8-E)/CAP)
        if abs(l*(1-x)+n*(1-y)) > cost:
            return False
    return True


def records():
    fields = high()
    assert max(sum(root((F(3, 2) if i == j else 1)*H2(c, 2, 1))
                   for j,c in enumerate(p)) for p in fields
               for i in indices(p)) < F(226, 100)
    rows = []
    nums = Counter()
    for d in sorted({p[i][0] for p in fields for i in indices(p)}):
        profiles = [(p, i, k) for p in fields for i in indices(p)
                    if p[i][0] == d for k in indices(p)]
        for v, X, Y, m in short(d):
            nums['lengths'] += 1
            x, w = F(X, m*v), F(Y, m*v)
            for a, j, y, t, E in iw(d, v, X, Y, m):
                if E > 8 or 2*x+y < F(3, 5):
                    continue
                if not all(2*d*(l*w+n*t)**2 <= H2(profiles[0][0][profiles[0][1]], l, n)
                           for l,n in [(2,1),(2,-1),(4,1),(1,1)]):
                    continue
                nums['indicators'] += 1
                for p,i,k in profiles:
                    if not allowed(p, i, k, v):
                        continue
                    nums['profiles'] += 1
                    if passes(p, i, k, x, y, w, t, E):
                        rows.append((ds(p),p[k][0],d,v,X,Y,m,a,j))
    return nums, rows


# m, index d=5 or d=0 (8,40), epsilon, omega, lambda, then
# 1000 times l,n,xi,theta,rho,I,J,K,sigma,tau.
table = [
 (3,5, 0,1,0, 1359,652,617,246,351, 0,423,29,-59,31),
 (3,5, 0,1,4, 6967,4940,4045,697,1649, 0,20000,-6126,351,1380),
 (4,0, 1,0,0, 1000,500,449,0,0, -2000,2000,0,-447,335),
 (4,0,-1,0,0, 1000,500,448,0,0, -590,705,0,132,112),
 (4,5, 1,0,0, 1000,330,475,107,74, -1784,1733,0,-376,294),
 (4,5,-1,1,0, 1735,573,634,269,415, -1414,1262,0,248,220),
 (4,5,-1,1,2, 2578,803,783,115,459, -1249,1238,0,275,208),
 (4,5,-1,1,4, 6262,2163,2332,285,1274, -2945,3423,0,872,547),
]


def dot(x, y):
    return sum(a*b for a,b in zip(x,y))


def certificates():
    two = [(1,1),(-F(1,2),1),(0,-1),(0,0)]
    three = [(1,1),(-F(1,3),1),(0,-F(1,2)),(0,0)]
    roots = [F(223606,10**5), F(223607,10**5)]
    assert roots[0]**2<5<roots[1]**2
    for m, d, sign, om, lam, *weights in table:
        l,n,xi,theta,rho,I,J,K,sigma,tau = (F(a,1000) for a in weights)
        h = max(om-F(lam,2),F(0))
        L = (l,n,om)
        B = (-l-h,-n-h/2,-F(lam,2))
        C = (I,J,K)
        margin = F(10)
        for (a,ap),(j,jp),s,r in product(two,three,[-1,1],roots):
            t = (s*a*j/r,-s*ap*j/r,-s*a*jp/r)
            cost = dot(L,t)+xi
            if d==5:
                cost -= (dot(B,t)-rho)**2/(8*theta)
            if (sign==0 or s==sign) and (a==1 if m==3 else j==1):
                cost -= (dot(C,t)-sigma)**2/(8*tau)
            margin = min(margin,cost)
        assert margin > F(4, 10**5)
        if m==3:
            x=y=F(1,3)
            alpha=0
            g=F(1,2)
            energy=F(2,3)
            A0=(1,-1,0)
        else:
            x=alpha=F(1,4)
            y=F(1,2)
            g=F(1,6)
            energy=2
            A0=(1,-2,-1)
        if d==0:
            rest=root(F(3,16))+root(F(1,40))
        else:
            rest=2*root(max(F(9*om**2,4),l*l+n*n)/15)
            if m==4:
                c8 = max(abs(l-om),abs(-l/3-om),2*n)
                c40 = max(abs(l+om),abs(-l/3+om),2*n)
                rest=max(rest,root(c8*c8/8)+root(c40*c40/40))
        val = (l*(1-x)+n*(1-y)+F(lam,2)*(1-alpha)+h*(1-x-y/2+g)
               + min(om-F(lam,2),F(0))-xi-theta-tau-rest-EPS
               -max(dot(C,A0)/(r*m) for r in roots))
        low = val-2*abs(B[0])/CAP-2*abs(B[1])*root((8-F(energy))/CAP)
        if lam==0:
            assert low > (F(46,100) if om else F(16,1000))
        if om:
            assert val > {0: F(581,1000), 2:F(1), 4:F(787,1000)}[lam]+EPS
            if m == 3:
                assert val > {0: F(73,100), 4:F(138,100)}[lam]+EPS
    print("  spectral certificates", len(table))


def run():
    nums, rows = records()
    print('Two genuine pairs, upper member at least 2000',
          *(nums[k] for k in ['lengths','indicators','profiles']),len(rows))
    print('  small pairs',sorted(Counter(r[-3:] for r in rows).items()))
    assert len(rows)==15
    assert all(r[2:6]==(5,5,5,1) for r in rows)
    for ks, e, *_, m,a,j in rows:
        assert (m,a,j) in [(3,3,1),(4,6,2),(6,10,2),(6,12,4)]
        assert (ks,e) in [((5,8,40),d) for d in (5,8,40)] + [
                ((5,15,15),5), ((5,20,20),5)]
        assert ks!=(5,20,20) or m==3
    certificates()


if __name__=='__main__':
    run()
