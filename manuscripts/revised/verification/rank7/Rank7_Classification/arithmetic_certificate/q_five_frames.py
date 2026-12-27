"""One moving pair with no quadruple and at most one four.

The matrix search and the projections use only the Python standard library.
Run this file directly to reproduce the spectrum bounds and the final tables.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product, permutations, combinations_with_replacement as cwr
from math import gcd, isqrt, lcm, prod
from q_static import (mass, normclass, v, bounds, inverse_bound, trace, unit,
                      upper_root, square)
from q_five_arithmetic import finite, symbolic
from q_five_moments import targets, test

if not __debug__:
    raise SystemExit("Run with assertions enabled (no -O).")

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def interp(e,x):
    return tuple(a*b for a,b in zip(e,x))


def specof(fac):
    """Store squarefree radicands, with 0 for a rational row."""
    assert all(g<=2 for g,d,f in fac)
    return tuple((f,0 if g==1 else d if d%4 else d//4) for g,d,f in fac)


def tau(sp):
    return tuple(x for f,d in sp for x in (f,)*(1+bool(d)))


def solve(rows,first=0):
    """Solutions orthogonal to the rows with x[0]=first.

    Returns free positions, pivot positions, integer denominator q
    and numerator rows, with constant in the first position.
    """
    a = [[F(x) for x in r[1:]]+[F(-first*r[0])] for r in rows]
    pivots = []
    for j in range(6):
        k = len(pivots)
        s = next((i for i in range(k,len(a)) if a[i][j]),None)
        if s is None:
            continue
        a[s],a[k] = a[k],a[s]
        a[k] = [x/a[k][j] for x in a[k]]
        for i in range(len(a)):
            if i!=k and a[i][j]:
                a[i] = [x-a[i][j]*y for x,y in zip(a[i],a[k])]
        pivots.append(j+1)
    assert len(a)==len(pivots)
    rem = [j for j in range(1,7) if j not in pivots]
    q = lcm(*(x.denominator for row in a for x in row))
    z = [tuple([int(row[6]*q)]+[-int(row[j-1]*q) for j in rem]) for row in a]
    return rem,pivots,q,z


def uv(frame):
    rem,pv,q,z = solve(tuple(r for pair in frame for r in pair))
    ans = []
    for j in range(len(rem)):
        row = [0]*7
        row[rem[j]] = q
        for i,t in zip(pv,z):
            row[i] = t[j+1]
        g = gcd(*row)
        ans.append(tuple(x//g for x in row))
    return tuple(ans)


def directions(norm,first,rows):
    """Integer points by completing squares in the last variable."""
    if norm<first**2:
        return
    rem,pv,q,z = solve(rows,first)
    b = [t[-1] for t in z]
    d = dot(b,b)+q*q
    limit = isqrt(norm-first**2)
    for x in product(range(-limit,limit+1),repeat=len(rem)-1):
        s = norm-first**2-dot(x,x)
        if s<0:
            continue
        a = [dot(t,(1,)+x) for t in z]
        p = dot(a,b)
        disc = p*p-d*(dot(a,a)-s*q*q)
        if disc<0 or not square(disc):
            continue
        for r in sorted({isqrt(disc),-isqrt(disc)}):
            if (r-p)%d:
                continue
            last = (r-p)//d
            h = [u+w*last for u,w in zip(a,b)]
            if any(k%q for k in h):
                continue
            row = [first]+[0]*6
            for j,t in zip(rem,x+(last,)):
                row[j] = t
            for j,t in zip(pv,h):
                row[j] = t//q
            yield tuple(row)


def canonical(rows):
    """Signed column permutations fix the first coordinate."""
    return tuple(sorted(max(t,tuple(-x for x in t)) for t in list(zip(*rows))[1:]))


def extend(norm,first,rows,parity=None):
    seen = set()
    for r in directions(norm,first,rows):
        if parity and any((x-y)%2 for x,y in zip(r,parity)):
            continue
        name = canonical(rows+(r,))
        if name not in seen:
            seen.add(name)
            yield r


@cache
def frames(sp):
    """Return frames, ordered by the specified character orbit types."""
    if not sp:
        return ((),)
    out = []
    f,d = sp[-1]
    for frame in frames(sp[:-1]):
        rows = tuple(r for pair in frame for r in pair)
        if not d:
            for x in extend(f,1,rows):
                out.append(frame+((x,),))
            continue
        a = 2 if d%4==1 else 1
        if f*a*a%(2*abs(d)):
            continue
        g = f*a*a//2
        seen = set()
        for y in extend(g//abs(d),0,rows):
            for x in extend(g,a,rows+(y,),y if a==2 else None):
                name = min(canonical(rows+(x,y)),canonical(rows+(x,tuple(-t for t in y))))
                if name in seen:
                    continue
                seen.add(name)
                out.append(frame+((x,y),))
    return tuple(out)


def bezout(v):
    def step(a,b):
        if not b:
            return a,1,0
        g,x,y = step(b,a%b)
        return g,y,x-(a//b)*y
    w = []
    g = 0
    for x in v:
        g,a,b = step(g,x)
        w = [a*j for j in w]+[b]
    assert g==1
    return w


def coefficients(spec,s,h,v,frame):
    """Recover the residue of gamma modulo one and the fixed integer tensor."""
    n = dot(v,v)
    def trit(pair,d,i,j,k):
        x = pair[0]
        a = x[i]*x[j]*x[k]
        if not d:
            return a
        y = pair[1]
        b = x[i]*y[j]*y[k]+y[i]*x[j]*y[k]+y[i]*y[j]*x[k]
        return F(2*(a+d*b),x[0]**3)
    out = {}
    for i,j,k in cwr(range(1,7),3):
        static = sum(F(trit(pair,d,i,j,k),f) for pair,(f,d) in zip(frame,spec))
        mix = h[i]*v[j]*v[k]+v[i]*h[j]*v[k]+v[i]*v[j]*h[k]
        out[i,j,k] = static+s*h[i]*h[j]*h[k]+mix/n
    w = bezout(v)
    gamma = -sum(out[tuple(sorted((i,j,k)))]*w[i]*w[j]*w[k]
                 for i,j,k in product(range(1,7),repeat=3))%1
    z = {t:a+gamma*prod(v[i] for i in t) for t,a in out.items()}
    if any(x.denominator!=1 or (x<0 and not prod(v[i] for i in t)) for t,x in z.items()):
        return
    return gamma,{t:int(x) for t,x in z.items()}


def baseh(spec, Fr):
    s = mass(tau(spec))
    h = tuple(((F(j == 0) - sum((F(len(B) * B[0][j], f * B[0][0])
                for (f, d), B in zip(spec, Fr)))) / s for j in range(7)))
    return (s, h)


def duals(spec, Fr, U, h):
    """Reconstruct the involution, including signs before orientation."""
    pp = [R[0] for R in Fr] + [R[1] for R, (f, d) in zip(Fr, spec) if d > 0] + [h] + list(U)
    nn = [R[1] for R, (f, d) in zip(Fr, spec) if d < 0]
    du = []
    ep = []
    for i in range(7):
        choices = [(j, a) for j in range(7) for a in [1, -1]
                    if all((x[i] == a * x[j] for x in pp))
                    and all((x[i] == -a * x[j] for x in nn))]
        if len(choices) != 1:
            return None
        j, a = choices[0]
        du.append(j)
        ep.append(a)
    return (tuple(du), tuple(ep))


def evalnz(spec, Fr, w):
    return tuple((len(g) * dot(g[0], w) // g[0][0] for g in Fr))


def symbols(D, Fr, spec):
    du, e = D
    for a in product((1, -1), repeat=sum((x == y for x, y in enumerate(du))) - 1):
        it = iter(a)
        w = (1,) + tuple((next(it) if du[i] == i else 0 for i in range(1, 7)))
        if any((dot(w, R[1]) for (f, d), R in zip(spec, Fr) if d < 0)):
            continue
        if any((f % 2 and (dot(w, R[0]) != R[0][0] or (d != 0 and dot(w, R[1])))
                    for (f, d), R in zip(spec, Fr))):
            continue
        yield w


def orient_finite(h, v):
    if any((not y and (not x or x.denominator != 1) for x, y in zip(h, v))):
        return
    for t in (1, -1):
        V = tuple((t * x for x in v))
        E = tuple((1 if y > 0 or (not y and x > 0) else -1 for x, y in zip(h, V)))
        yield (E, V)


def residues(sp, Fr):
    """Reduce in F2 or F4. Codes 2 and 3 represent the two nonscalar elements."""
    rs = []
    for (f, d), G in zip(sp, Fr):
        a = G[0]
        if not d:
            r = tuple((h % 2 for h in a))
            rs.append(r)
            continue
        b = G[1]
        if d % 4 == 1:
            if d % 8 == 5 and any((x % 2 for x in b)):
                for t in (0, 1):
                    rs.append(tuple((2 * (y % 2) + ((x - y) // 2 + t * y) % 2
                                for x, y in zip(a, b))))
            else:
                for t in (0, 1):
                    rs.append(tuple((((x - y) // 2 + t * y) % 2 for x, y in zip(a, b))))
        else:
            r = tuple(((x + d * y) % 2 for x, y in zip(a, b)))
            rs.extend([r, r])
    return tuple(rs)


@cache
def block(c, sp, Fr, b, y, k=None):
    """Test the dyadic grouping, allowing an unknown rational last row at k."""
    rows = residues(sp, Fr)
    groups = defaultdict(list)
    for i, z in enumerate(rows):
        groups[z].append(i)
    sets = list(groups.values()) + [[], [], []]
    fs = tau(sp)
    B = [x for x, (f, d) in zip(b, sp) for j in range(1 + bool(d))]
    Y = [x for x, (f, d) in zip(y, sp) for j in range(1 + bool(d))]
    a = (2 - sum(Y) - (y[-1] if k else 0)) // 2
    if any(((fs[h] * B[h] - 4 * b[0]) % 8 for h in sets[0])):
        return False
    for i in range(len(groups) + 1) if k else [-1]:
        if 0 <= i < len(groups) and max(rows[sets[i][0]]) >= 2:
            continue
        if i == 0 and v(k, 2) >= 3 and b[0] % 2:
            continue
        for j, r in cwr(range(len(sets)), 2):
            if c % 8 != 1 and j != r:
                if c % 2 == 0 or any((sets[g] and max(rows[sets[g][0]]) < 2 for g in (j, r))):
                    continue
            if c % 8 == 5:
                # A separated inert pair has conjugate nonscalar residues.
                # The omitted rational row can share neither block.
                if j != r and i in (j, r):
                    continue
                if j == r and sets[j] and max(rows[sets[j][0]]) >= 2:
                    continue
            ok = True
            for g, ii in enumerate(sets):
                n = int(g == j) + int(g == r)
                w = sum((B[h] for h in ii)) + n + (b[-1] if g == i else 0)
                u = sum((Y[h] for h in ii)) + a * n + (y[-1] if g == i else 0)
                if w != (4 if g == 0 else 0) or u != (2 if g == 0 else 0):
                    ok = False
                    break
                if n:
                    continue
                s = sum((F(1, fs[h]) for h in ii), F(0))
                if g == i:
                    if v(k, 2) != v(s.denominator, 2):
                        ok = False
                        break
                elif s.denominator % 2 == 0:
                    ok = False
                    break
            if ok:
                return True
    return False


def fixed_orientation(U, h):
    E = {}
    for i in range(1, 7):
        if all((not v0[i] for v0 in U)):
            if not h[i] or h[i].denominator > 1:
                return
            E[i] = 1 if h[i] > 0 else -1
    return E


def common(rec, tail=False):
    """Project and test the indicators for a partial or full frame."""
    c, fs, fac, j = rec[:4]
    ts = set(targets(rec, tail))
    if not ts:
        return
    assert all((g <= 2 for g, d, f in fac))
    sp = specof(fac)
    for Fr in frames(sp):
        U = uv(Fr)
        s, h = baseh(sp, Fr)
        fixed = fixed_orientation(U, h)
        if fixed is None:
            continue
        D = duals(sp, Fr, U, h)
        if D is None:
            continue
        work = {(t, b, y, r) for t, b, y, r in ts
                    if not b or block(c, sp, Fr, b, y, 2 ** rec[5] if tail else None)}
        if not work:
            continue
        for w in symbols(D, Fr, sp):
            if any((D[0][i] == i and abs(h[i]) == 1 and (w[i] != a) for i, a in fixed.items())):
                continue
            t = evalnz(sp, Fr, w)
            vals = {r for t0, b, y, r in work if all((x is None or x == z for x, z in zip(t0, t)))}
            if not vals:
                continue
            yield (Fr, U, s, h, D, w, t, vals)


def lines(rec):
    """Orient, reconstruct, and impose the two parity and four-row tests."""
    c, fs, fac, j, starts = rec
    sp = specof(fac)
    rho = normclass(c) if j else 1
    for Fr, U, s, h, D, w, t, vals in common(rec):
        v0 = U[0]
        N = dot(v0, v0)
        z = F(c, 1) / (N * s * rho)
        if isqrt(z.numerator) ** 2 != z.numerator or isqrt(z.denominator) ** 2 != z.denominator:
            continue
        Q = 1 - sum((F(x, f) for x, (f, d) in zip(t, sp)))
        for E, V in orient_finite(h, v0):
            if any((E[i] * E[q] != D[1][i] for i, q in enumerate(D[0]))):
                continue
            hh = interp(E, h)
            vv = interp(E, V)
            FF = tuple((tuple((interp(E, x) for x in R)) for R in Fr))
            data = coefficients(sp, s, hh, vv, FF)
            if not data:
                continue
            gamma, Z = data
            nu = interp(E, w)
            for bit in [0, 1]:
                if any((nu[i] == -1
                            and any(((Z[tuple(sorted((i, j, D[0][j])))]
                            + bit * vv[i] * vv[j] ** 2) % 2
                            for j in range(1, 7)))
                            for i in range(1, 7))):
                    continue
                for n, step, val in starts:
                    if val not in vals:
                        continue
                    p = inverse_bound(c,fs,n)
                    lo, hi = bounds(c, fs, s, s, p)
                    if fs[0]>4:
                        if lo<=Q<=hi:
                            yield (t,nu,hh,vv,FF,gamma,bit,D[0],Q,n,step,Z)
                    elif any((l <= Q <= h1 and 2 * a == t[0]
                                and block(c, sp, Fr, b, y)
                                and restrict(hh, vv, FF, gamma, bit, b, nu)
                                for l, h1, b, a, y in test(c, fs, fac, val, lo, hi))):
                        yield (t, nu, hh, vv, FF, gamma, bit, D[0], Q, n, step, Z)


def restrict(h, vv, FF, gamma, bit, b, nu):
    """Use the trace of the dimension row and divisibility of the A restriction."""
    N = dot(vv, vv)
    for k in range(4):
        P = [2 * x + y * N * (gamma + bit + 2 * k) for x, y in zip(h, vv)]
        if all(((P[i] + sum((x * len(R) * F(R[0][i], R[0][0])
                    for x, R in zip(b, FF))))
                    % (8 if nu[i] == -1 else 4) == 0
                    for i in range(7))):
            return True
    return False


def preliminary():
    for sp,num in [(((4,0),(5,5),(6,0),(6,0)),0),
                   (((4,0),(5,0),(5,0),(6,0),(6,0)),2)]:
        assert len(frames(sp))==num
        for fr in frames(sp):
            v0, = uv(fr)
            s,h = baseh(sp,fr)
            assert s==F(1,60)
            for e,vv in orient_finite(h,v0):
                new = tuple(tuple(interp(e,x) for x in pair) for pair in fr)
                assert not coefficients(sp,s,interp(e,h),interp(e,vv),new)


def seven(rec,tail):
    """See the seven-column argument for these records."""
    c,fs,fac,j = rec[:4]
    assert c in (5,8) and tail==(len(fs)==4)
    if fac[1][0]==3:
        assert fac[1]==(3,7,7)
        v7 = 1
    else:
        assert fac[1:3]==((2,-7,7),(1,1,7))
        v7 = 0
    k = rec[4] if tail else fs[-1]
    assert v(k,7)%2==v7


def partial(rec,data):
    c,fs,fac,j,C,e,w = rec
    assert c==5 and len(data)==3
    if fs==(4,5,5,8):
        assert e>=5
        expected = {(2,-1,5)}
    else:
        assert fs==(4,5,9,9) and e>=4
        expected = {(6,-1,10),(54,-15,14),(14,15,54)}
    grams = set()
    for fr,(x,y),s,*rest in data:
        grams.add((dot(x,x),dot(x,y),dot(y,y)))
        assert s==mass(fs)
    assert grams==expected
    print("Large k",fs,"v2(k) at least",e,"Gram",sorted(grams))


def compare_psu(vv,du,Z,r):
    """All 343 coefficients, against the Pieri model generated in the inventory."""
    from pathlib import Path
    import json
    root = Path(__file__).resolve().parents[1]
    models = json.loads((root/'realized_rings.json').read_text())['rings']
    model = next(m['N'] for m in models if m['id']=='PSU35')
    def mult(i,j,k):
        a,b,c = sorted((i,j,du[k]))
        if not a:
            return int(b==du[c])
        return Z[a,b,c]+r*vv[a]*vv[b]*vv[c]
    for tail in permutations(range(1,7)):
        p = (0,)+tail
        if all(mult(i,j,k)==model[p[i]][p[j]][p[k]] for i,j,k in product(range(7),repeat=3)):
            assert p==(0,5,6,4,3,2,1)
            print("PSU(3)_5 relabeling",p)
            return
    raise AssertionError("Unknown multiplication table")


def twins(fs,nu,h,vv,FF,du,values):
    """Check the two tables excluded by joint counting and the negative alternative."""
    p = (0,4,5,1,2,3,6) if fs[0]==4 else tuple(range(7))
    def order(row):
        return tuple(row[i] for i in p)
    assert order(vv)==(0,2,2,2,1,1,2)
    assert tuple(9*x for x in order(h))==(9,-8,-8,1,5,5,10)
    fr = tuple(order(row) for pair in FF for row in pair)
    if fs[0]==4:
        assert nu==(1,)*7 and du==tuple(range(7))
        assert fr==((1,0,0,1,-1,-1,0), (2,1,1,-2,0,0,0),
                    (0,-1,1,0,0,0,0), (1,0,0,1,3,-1,-2), (1,0,0,1,-1,3,-2))
    else:
        assert fr==((2,1,1,-2,0,0,0), (0,-1,1,0,0,0,0),
                    (1,0,0,1,-1,-1,0), (0,0,0,0,1,-1,0), (1,0,0,1,1,1,-2))
        if du==tuple(range(7)):
            assert values[4,4,4]==-1
            return 'negative'
        assert du==(0,1,2,3,5,4,6)
    assert min(values.values())>=0

    # Character inversion in the order 1,I,J,P,Y,W,Z of the two tables.
    star = tuple(p.index(du[i]) for i in p)
    def mul(i,j):
        assert i and j
        return (int(i==star[j]),)+tuple(values[tuple(sorted((p[i],p[j],p[star[k]])))]
                                       for k in range(1,7))
    assert mul(3,3)==(1,4,4,4,2,2,4)
    assert mul(1,1)==(1,4,3,3,2,2,4) and mul(2,2)==(1,3,4,3,2,2,4)
    for i in (4,5,6):
        assert mul(i,star[i])[1]>0
    if fs[0]==4:
        a = mul(1,4)
        assert a==(0,2,2,2,1,1,2)
        assert mul(3,4)==tuple(x+(i==4) for i,x in enumerate(a))
        assert mul(1,2)==tuple(2*x-(i in (1,2)) for i,x in enumerate(a))
        for i in (1,2):
            assert mul(i,6)==tuple(2*x for x in mul(i,4))
    return 'twins'


def terminals(result):
    expected = {
        (5,(4,5,5,9,9),(5,)) : 1,
        (5,(4,5,5,16,16),(5,)) : 9,
        (5,(4,5,5,16,16),(5,-4)) : 1,
        (5,(4,5,8,8,36),()) : 4,
        (5,(5,5,8,8,8),(5,8)) : 4,
        (5,(5,5,8,8,8),(5,-8)) : 4,
        (8,(4,7,7,8,28),(-7,)) : 2,
        (8,(4,8,8,16,16),(-4,-8)) : 2,
        (8,(7,7,7,8,8),(-7,-8)) : 4,
        (12,(4,8,8,8,12),(8,)) : 1,
        (24,(4,6,6,8,12),()) : 2,
        (60,(4,5,6,6,12),()) : 2
    }
    short = Counter()
    for (c,fs,fac,j,starts),ls in result.items():
        key = c,fs,tuple(d for g,d,f in fac if g==2)
        assert expected.pop(key)==len(ls) and len(starts)==1
        s = mass(fs)
        T = unit(c)
        print("Frame",key,len(ls),starts,"Q",sorted(set(row[-4] for row in ls)))
        for t,nu,h,vv,FF,gamma,bit,du,Q,n,step,Z in ls:
            N = dot(vv,vv)
            if fs==(4,5,5,9,9):
                assert starts==((12,24,6),) and nu==(1,)*7 and t[0]==0
                assert s==F(23,180) and Q==F(17,45) and N==23
                assert h[2]==h[3]==F(25,23) and vv[2:4]==(1,1)
                assert FF[0][0][2:4]==(-1,-1)
                assert all(u[2:4]==(0,0) for u in FF[1])
                assert FF[2][0][2:4]==(2,-1) and FF[3][0][2:4]==(-1,2)
                assert tuple(x-y for x,y in zip(FF[2][0],FF[3][0]))==(0,0,3,-3,0,0,0)
                assert trace(T,n)==103682 and trace(T,n)/s>810000
                continue
            if c*s*s>1:
                assert c*s*s*(trace(T,n)-2)==trace(T,n)+2
            elif fs==(7,7,7,8,8):
                assert (c,n,step,Q,N)==(8,6,12,F(1,14),126)
                assert gamma in (F(59,567),F(221,567))
                p = inverse_bound(c,fs,n+step)
                assert bounds(c,fs,s,s,p)[1]<Q
            else:
                assert min(vv[1:])>0 and max(map(abs,h))<3
                w = F(min(vv[1:])**2,N)
                if fs in ((4,5,5,16,16),(5,5,8,8,8)):
                    assert (c,n,step)==(5,6,12) and Q in (F(1,10),F(7,20))
                    assert F(1,72)<=w<=F(1,18)
                    first = n+step
                elif c==5:
                    assert (n,step,Q,w)==(84,168,F(17,90),F(9,196))
                    first = n
                else:
                    assert (c,n,step,Q,w)==(8,12,24,0,F(1,119))
                    first = n
                D0 = trace(T,first)/s
                assert D0>10**8 and w*(D0-1/s)>1403**2
                assert (upper_root(w)+F(3,10**4))**2 < F(57,1000)
                p = 1/D0
                if c==5:
                    loss = 0 if fs[-1]!=36 else F(1,3)
                    twice = (14*s+2*Q-22*p-4*upper_root(7*p))/3-2*upper_root(F(1,5))-loss
                else:
                    twice = 2*(s-p)
                assert twice>F(166,1000)
                if first==n:
                    continue
            sq = (trace(T,n)-2)/(s*N**3)
            g = F(isqrt(sq.numerator),isqrt(sq.denominator))
            assert g*g==sq
            if fs==(7,7,7,8,8):
                assert g==F(20,81) and (g-gamma)%1
            if c in (24,60):
                assert (g,gamma+bit)=={24:(F(48,25),F(2,25)),60:(F(15,16),F(31,16))}[c]
            if (g-gamma-bit)%2:
                continue
            values = {t:x+int(g-gamma)*prod(vv[i] for i in t) for t,x in Z.items()}
            if c==8:
                assert n==2 and g==F(2,9)
                compare_psu(vv,du,Z,int(g-gamma))
                short['psu']+=1
            elif c==12:
                assert n==4 and t[-1]==8 and s==F(7,24)
                short['twelve']+=1
            else:
                assert c==5 and n==6 and g==F(40,81)
                short[twins(fs,nu,h,vv,FF,du,values)]+=1
    assert not expected and short==dict(twins=2,negative=1,psu=1,twelve=1)
    print("Short substitutions",dict(short))


def main():
    preliminary()
    result = {}
    for tail,rows in ((True,symbolic()),(False,finite())):
        raw = Counter()
        passed = Counter()
        sevens = []
        large = []
        for rec in rows:
            raw[rec[0]]+=1
            if next(targets(rec,tail),None) is None:
                continue
            passed[rec[0]]+=1
            if rec[1][:4]==(4,7,7,7):
                seven(rec,tail)
                sevens.append(rec)
            elif tail:
                cases = list(common(rec,True))
                if cases:
                    partial(rec,cases)
                    large.append(rec[1])
            else:
                matches = list(lines(rec))
                if matches:
                    assert rec not in result
                    result[rec]=matches
        counts = sum(raw.values()),sum(passed.values()),len(sevens)
        print("Symbolic" if tail else "Finite",counts,"by field",dict(raw),dict(passed))
        assert counts==((311,38,4) if tail else (287,75,8))
        if tail:
            assert sorted(large)==[(4,5,5,8),(4,5,9,9)]
    terminals(result)


if __name__=='__main__':
    main()
