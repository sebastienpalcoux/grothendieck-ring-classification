"""Integral reductions through rank seven, including tests for a singleton extension."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd, isqrt, lcm
from group_models import labelled, relabel

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
I = range(7)
expected = [{}, {1}, {2}, {3,6}, {4,10,12}, {5,8,14,20,21,24,60},
           {6,12,18,24,30,36,60,72,168,462}]

def dot(x, y):
    return sum(a*b for a,b in zip(x,y))

def profiles(k=7, lo=3, u=1, v=1):
    if k == 1:
        if v % u == 0 and v >= lo*u:
            yield (v//u,)
        return
    for a in range(max(lo, v//u+1), k*v//u+1):
        for tail in profiles(k-1, a, a*u-v, a*v):
            yield (a, *tail)

def parts(n, lo=1):
    if n == 0:
        yield ()
    for a in range(lo, n+1):
        for tail in parts(n-a, a):
            yield (a, *tail)

def splits(p):
    c = Counter(p[:-1])
    for partition in product(*(parts(m) for m in c.values())):
        yield sorted([(f,m) for f,part in zip(c,partition) for m in part],
                     key=lambda t: t[0]*t[1])

def eliminate(mat, size):
    """Integer elimination on size unknowns. Keep the remaining columns as right sides."""
    piv,free = [],[]
    for j in range(size):
        h = len(piv)
        i = next((i for i in range(h,len(mat)) if mat[i][j]),None)
        if i is None:
            free.append(j)
            continue
        mat[h],mat[i] = mat[i],mat[h]
        r = mat[h]
        for i,s in enumerate(mat):
            if i != h and s[j]:
                t = [r[j]*x-s[j]*y for x,y in zip(s,r)]
                g = gcd(*t) or 1
                mat[i] = [x//g for x in t]
        piv.append(j)
    L = lcm(1,*(mat[i][j] for i,j in enumerate(piv)))
    for i,j in enumerate(piv):
        mat[i] = [x*(L//mat[i][j]) for x in mat[i]]
    return piv,free,L,mat


@lru_cache(None)
def extensions(rows, f, m, size):
    """Next aggregate w has w[0]=m and dot(w,w)=mf."""
    piv,free,b,mat = eliminate([[*w[1:], -m*w[0]] for w in rows], size)
    assert len(piv) == len(rows)
    affine = [tuple(-r[j] for j in free)+(r[-1],) for r in mat]
    v = [r[-2] if free else 0 for r in affine]
    A = b*b+dot(v,v)
    # Symmetry of the previous rows under column signs and permutations
    cols = [tuple(w[j+1] for w in rows) for j in range(size)]
    n = m*(f-m)
    out = []
    def search(x, rem):
        k = len(x)
        if k+1 < len(free):
            h = isqrt(rem)
            key = cols[free[k]]
            lo = max([0 if not any(key) else -h] +
                     [a for i,a in enumerate(x) if cols[free[i]] == key])
            for a in range(lo,h+1):
                search(x+[a],rem-a*a)
            return
        # Pivot coordinates are (u+tv)/b, t the last free coordinate
        u = [r[-1] for r in affine]
        for j,h in enumerate(x):
            for i,r in enumerate(affine):
                u[i] += h*r[j]
        B,C = dot(u,v), dot(u,u)-b*b*rem
        disc = B*B-A*C
        if disc < 0 or isqrt(disc)**2 != disc:
            return
        for root in {-B-isqrt(disc), -B+isqrt(disc)}:
            if root % A or (not free and root):
                continue
            t = root//A
            z = [a+t*c for a,c in zip(u,v)]
            if any(a % b for a in z):
                continue
            w = [0]*size
            for j,a in zip(free,x+[t]):
                w[j] = a
            for j,a in zip(piv,z):
                w[j] = a//b
            if any(a < 0 and not any(c) for c,a in zip(cols,w)):
                continue
            if any(cols[i] == cols[j] and w[i] > w[j] for i,j in combinations(range(size),2)):
                continue
            out.append((m,*w))
    if n >= 0:
        search([],n)
    return tuple(out)

def embeddings(D, blocks, size, rows=()):
    if len(rows) < len(blocks):
        for w in extensions(rows, *blocks[len(rows)], size):
            yield from embeddings(D, blocks, size, rows+(w,))
        return
    scales = tuple(-D//f for f,m in blocks)
    fp = tuple(dot(c,scales) for c in zip(*rows))
    if all(fp[1:]):
        d = (1, *(abs(x) for x in fp[1:]))
        assert dot(d,d) == D
        tags = (1,*fp[1:])
        yield d, tuple(tuple(-x if y < 0 else x for x,y in zip(w,tags)) for w in rows)

def restrictions(i, D, d, blocks, rows, singleton=False):
    """Compressed S, row i. Omit vacuum coordinate v0."""
    f,m = blocks[i]
    # In the singleton extension the two dimension rows restrict to d.
    mult = 2 if singleton else 1
    alpha = m*(D//f)
    v0 = mult*alpha
    non_diag = []
    for j,(g,n) in enumerate(blocks):
        if j != i:
            step = m*D//gcd(m*g,n*f)
            h = isqrt((m*D*D-1)//n)//step
            non_diag.append((j,n,range(-h*step,h*step+1,step)))
    cols = list(zip(*rows))
    upper = [D*(sum(c)+mult*x-2*int(singleton and j==0)) for j,(c,x) in enumerate(zip(cols,d))]
    v = [0]*len(blocks)
    for xs in product(*(ran for j,n,ran in non_diag)):
        s, norm = m*D-v0, mult*alpha*alpha
        for (j,n,_),a in zip(non_diag,xs):
            v[j] = a
            s -= n*a
            norm += n*a*a
        if s % alpha:
            continue
        v[i] = s//m
        if 2*(norm+s*v[i]) > m*D*(D+v[i]):
            continue
        dr = [x*v0+dot(v,c) for c,x in zip(cols,d)]
        if all(z % D == 0 and 0 <= z <= b for z,b in zip(dr,upper)):
            yield tuple(v), tuple(z//D for z in dr)

def admissible_rows(D, d, b, w, line, singleton=False):
    """All simultaneous choices of compressed S rows and restrictions."""
    opts = {}
    for i in sorted(range(len(b)), key=lambda j:-b[j][0]):
        opts[i] = list(restrictions(i, D, d, b, w, singleton))
        if not opts[i]:
            return
    order = sorted(opts, key=lambda i:len(opts[i]))

    def sub(y, avail):
        if len(y) == len(b):
            yield tuple(y[i] for i in range(len(b)))
            return
        i = order[len(y)]
        f,m = b[i]
        for v,r in opts[i]:
            if any(b[j][1]*v[j] != m*row[0][i] for j,row in y.items()):
                continue
            left = [h-2*(D//f)*a for h,a in zip(avail,r[1:])]
            if min(left) >= 0:
                yield from sub(y | {i:(v,r)}, left)

    cap = [2*D//line[i] if i in line else D*d[i] for i in range(len(d))]
    yield from sub({}, cap[1:])


def admissible(window, D, d, a):
    b = sum(d[j]**2 for j in a)
    return b in window[len(a)] and D % b == 0

def second(blocks, rows, opts):
    odd = [w[1:] for w,(f,m) in zip(rows,blocks) if f % 2]
    return any(all(dot(w,t) == 0 for w in odd) for t in product(*opts))

def subrings(N, dual):
    I = range(len(N))
    for k in range(1,len(N)-1):
        for subset in combinations(I[1:],k):
            a = (0,*subset)
            if all(dual[i] in a for i in a) and all(
                    not N[i][j][h] for i in a for j in a for h in I if h not in a):
                yield a

def fixed_lines(d,N,singleton=False):
    for i in range(1,len(N)):
        if d[i] == 1 and (singleton or any(N[i][j][j] for j in range(len(N)))):
            j,k = i,1
            while j:
                j,k = N[i][j].index(1),k+1
            yield i,k

def casimir(N):
    I = range(len(N))
    return [[sum(dot(A[i],A[j]) for A in N) for j in I] for i in I]

def shift(C,x,g):
    return tuple(dot(r,x)-g*a for r,a in zip(C,x))

def sphere(x,rem,bounds):
    i = len(x)
    h = min(isqrt(rem),bounds[i])
    if i == len(bounds)-1:
        if h*h == rem:
            for t in {h,-h}:
                yield (*x,t)
        return
    for t in range(-h,h+1):
        yield from sphere((*x,t), rem-t*t, bounds)

def decompose(w,f,C,N,d):
    """Split w/f into primitive rational idempotents supported at f."""
    I = range(len(w))
    for m in range(1,w[0]//2+1):
        for u in sphere((m,), m*(f-m), [m*x for x in d]):
            if dot(w,u) != m*f or any(shift(C,u,f)):
                continue
            if any(sum(u[i]*u[j]*N[i][j][k] for i in I for j in I) != f*u[k] for k in I):
                continue
            yield (f,m),u  # minimal rank
            yield from decompose(tuple(a-b for a,b in zip(w,u)),f,C,N,d)
            return
    yield (f,w[0]),w

def orbits(p,C,N,d):
    for f,m in Counter(p).items():
        w,r = (1,)+(0,)*(len(d)-1),1
        for g in set(p)-{f}:
            w,r = shift(C,w,g), r*(f-g)
        assert all(f*x%r == 0 for x in w)
        w = tuple(f*x//r for x in w)
        assert w[0] == m and dot(w,w) == f*m
        for block,u in decompose(w,f,C,N,d):
            if u != tuple(d):
                yield block,u


R = range(1, 7)

def duals(cols):
    I = range(len(cols))
    at = {x: [] for x in cols}
    for i, x in enumerate(cols):
        at[x].append(i)

    def pairings(ids):
        if not ids:
            yield {}
            return
        a = ids[0]
        for k, b in enumerate(ids):
            nxt = ids[1:] if k == 0 else ids[1:k] + ids[k + 1:]
            for q in pairings(nxt):
                yield {**q, a: b, b: a}
    for parts in product(*(pairings(group) for group in at.values())):
        u = {i: j for p in parts for i, j in p.items()}
        if u[0]:
            continue
        yield tuple((u[i] for i in I))

def systems(D, b, d, w):
    """Possible product slices T[i,j,:], using every singleton row."""
    R = range(1,len(d))
    pairs = [(i, j) for i in R for j in R if j >= i]
    cols = list(zip(d, *w))
    t = tuple(map(sum, cols))
    rows = [d] + [v for (f, m), v in zip(b, w) if m == 1]
    order = sorted(R, key=lambda i: -d[i])
    pivots, free, L, mat = eliminate([[r[j] for j in order] + [int(i == j) for j in range(len(rows))] for i, r in enumerate(rows)], len(R))
    constants = [r[len(R):] for r in mat]
    coeffs = [[a[j] for j in free] for a in mat]
    other = [(f, m, v) for (f, m), v in zip(b, w) if m > 1]
    opts = {}
    for i, j in sorted(pairs, key=lambda ij: d[ij[0]] * d[ij[1]]):
        h = min(d[i], d[j])
        opt = {}
        for e in [0, 1] if cols[i] == cols[j] else [0]:
            rhs = [r[i] * r[j] - e for r in rows]
            base = [dot(u, rhs) for u in constants]
            if any(base[len(pivots):]):
                continue
            xs = []
            cap = [min(h, d[a], (d[i] * d[j] - e) // d[a], t[a] if e else h) for a in order]
            for z in product(*(range(cap[k] + 1) for k in free)):
                values = [0] * len(d)
                values[0] = e
                for k, a in zip(free, z):
                    values[order[k]] = a
                for k, u, v in zip(pivots, base, coeffs):
                    r = u - dot(v, z)
                    if r < 0 or r > L * cap[k] or r % L:
                        break
                    values[order[k]] = r // L
                else:
                    if e:
                        a = [dot(v, values) for f, m, v in other]
                        if any((r < 0 or 0 < r < m for r, (f, m, v) in zip(a, other))):
                            continue
                    xs.append(tuple(values))
            if xs:
                opt[e] = xs
        if not opt:
            return
        opts[i, j] = opt
    for star in duals(cols):
        if any(((j == star[i]) not in opts[i, j] for i, j in pairs)):
            continue
        yield (star, {ij: o[star[ij[0]] == ij[1]] for ij, o in opts.items()})

def solve(d, b, w, star, op):
    """Join slices on triple orbits. Verify associativity and the aggregate idempotents."""
    I = range(len(d))
    R = I[1:]
    t = tuple(map(sum, zip(d, *w)))

    def orbit(a):
        return min(tuple(sorted(a)), tuple(sorted((star[i] for i in a))))
    keys = {ij: [orbit((*ij, k)) for k in I] for ij in op}
    domains = {}
    for ij, rows in op.items():
        if tuple(sorted((star[i] for i in ij))) < ij:
            continue
        v = keys[ij]
        domains[ij] = [dict(zip(v, x)) for x in rows if len(set(zip(v, x))) == len(set(v))]
        if not domains[ij]:
            return
    tr = [Counter((orbit((j, star[j], k)) for j in R)) for k in R]

    def good(H):
        """Require the correct regular trace as soon as its summands are assigned."""
        for k in R:
            s = t[k]
            for h, m in tr[k - 1].items():
                if h in H:
                    s -= m * H[h]
                elif s >= 0:
                    break
                else:
                    return False
            else:
                if s:
                    return False
        return True

    def recur(H, dom):
        if not dom:
            if not good(H):
                return
            A = [tuple(tuple(int(j == k) for k in I) for j in I)]
            for i in R:
                V = []
                for j in I:
                    if j == 0:
                        V.append(tuple(int(i == k) for k in I))
                        continue
                    V.append(tuple(H[orbit((i,j,star[k]))] for k in I))
                A.append(tuple(V))
            # For a symmetric based tensor, commute the multiplication matrices.
            for i in R:
                for j in range(1, i):
                    for k in R:
                        for l in R:
                            if sum((a * B[j][l] - c * B[i][l] for a, c, B in zip(A[i][k], A[j][k], A))):
                                return
            C = casimir(A)
            for (f, m), v in zip(b, w):
                if any(shift(C, v, f)):
                    return
                if any((sum((a * dot(row, v) for a, row in zip(v, M))) != f * v[i] for i, M in enumerate(A))):
                    return
            yield tuple(A)
            return
        o = min(dom, key=lambda x: (len(dom[x]), 0 if star[x[0]] == x[1] else 1))
        for add in dom[o]:
            f = H | add
            if not good(f):
                continue
            d2 = {}
            for q, rs in dom.items():
                if q == o:
                    continue
                overlap = add.keys() & rs[0].keys()
                if overlap:
                    if len(overlap) == 1:
                        k = next(iter(overlap))
                        vals = add[k]
                        rs = [r for r in rs if r[k] == vals]
                    else:
                        rs = [r for r in rs if all((add[k] == r[k] for k in overlap))]
                    if not rs:
                        break
                if not rs[0].keys() <= f.keys():
                    d2[q] = rs
            else:
                yield from recur(f, d2)
    yield from recur({}, domains)

def can(d, M):
    """Canonical tensor under permutations within each invariant class."""
    I = range(len(d))
    R = I[1:]
    s0 = tuple(((d[i], M[i][i][0], sum((M[i][j][j] for j in I))) for i in I))
    h = sorted(set(s0[1:]))
    g = [tuple((i for i in R if s0[i] == k)) for k in h]
    return min(tuple(M[i][j][k] for i in p for j in p for k in p)
               for a in product(*(permutations(z) for z in g))
               for p in [(0,) + sum(a, ())])

def reconstruct(rank, window):
    """Reconstruct commutative candidates using only the preceding ranks."""
    I = range(rank)
    R = I[1:]
    count = Counter()
    raw = {}
    for p in profiles(k=rank, lo=2 if rank<7 else 3):
        D = p[-1]
        if (rank>=6 and D % 2) or any((D % f for f in p)):
            continue
        count['profiles'] += 1
        for b in splits(p):
            count['splits'] += 1
            for d, w in embeddings(D, b, rank-1):
                count['rows'] += 1
                cols = list(zip(d, *w))
                if min(map(sum, cols)) < 0:
                    continue
                count['trace'] += 1
                if any((not admissible(window, D, d, [i for i in I if v[i] == v[0] * d[i]]) for v in w)):
                    continue
                count['kernels'] += 1
                opts = [(-1, 1) if cols.count(c) == 1 else (-1, 0, 1) for c in cols[1:]]
                if not second(b, w, opts):
                    continue
                count['indicators'] += 1
                for dual, op in systems(D, b, d, w):
                    count['duals'] += 1
                    for N in solve(d, b, w, dual, op):
                        count['tensors'] += 1
                        key = can(d, N)
                        if key in raw:
                            assert raw[key][0] == D and raw[key][3] == p
                        else:
                            raw[key] = (D, d, dual, p, N)
    count['classes'] = len(raw)
    out = {}
    for key, (D, d, dual, p, N) in raw.items():
        if any((not admissible(window, D, d, a) for a in subrings(N, dual))):
            continue
        count['subrings'] += 1
        h = dict(fixed_lines(d, N))
        opts = [(0,) if dual[i] != i else (1,) if i in h else (-1, 1) for i in R]
        b, w = zip(*orbits(p, casimir(N), N, d))
        if not second(b, w, opts):
            continue
        count['fixed'] += 1
        if next(admissible_rows(D, d, b, w, h), None) is not None:
            out[key] = (D, d, dual, p, N)
    count['final'] = len(out)
    print("Even commutative, rank" if rank >= 6 else "Commutative, rank", rank, dict(count))
    names = ('profiles', 'splits', 'rows', 'trace', 'kernels', 'indicators',
             'duals', 'tensors', 'classes', 'subrings', 'fixed', 'final')
    counts = {
        2: [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1],
        3: [3, 4, 2, 2, 2, 2, 3, 2, 2, 2, 2, 2],
        4: [12, 18, 7, 7, 7, 6, 11, 9, 4, 4, 4, 4],
        5: [97, 156, 44, 38, 31, 27, 44, 31, 14, 14, 13, 9],
        6: [1568, 2256, 865, 642, 382, 328, 241, 184, 41, 41, 38, 16],
        7: [7924, 18078, 25121, 15658, 4319, 3627, 982, 561, 188, 188, 170, 44],
    }
    assert [count[k] for k in names] == counts[rank]
    return out


def neutral_data(rank, tables):
    """Check the small-rank facts used in the dimension grading."""
    for D,d,dual,p,N in tables.values():
        if rank == 4 and D in (10,12):
            assert sorted(d) == {10:[1,1,2,2],12:[1,1,1,3]}[D]
            assert all(N[i][j][j] for i,x in enumerate(d) if x==1
                       for j,y in enumerate(d) if y>1)
        if rank != 5:
            continue
        if D == 14:
            # Dihedral free pairs, indexed by {+i,-i} for i=1,2,3.
            def pair(a):
                a %= 7
                return [0,1] if a==0 else [1+min(a,7-a)]
            def rule(i,j):
                if i<2:
                    return [(i+j)%2] if j<2 else [j]
                return pair(i-j) + pair(i+j-2)
            M = [[[rule(min(i,j),max(i,j)).count(k) for k in range(rank)]
                  for j in range(rank)] for i in range(rank)]
            assert can(d,N) == can([1,1,2,2,2],M)
        if D == 20:
            assert sorted(d) == [1,1,1,1,4]
        if D == 24:
            assert sorted(d) == [1,1,2,3,3]
            u = d.index(2)
            assert list(N[u][u]) == [int(x<=2) for x in d]
        if D == 60:
            assert sorted(d)==[1,3,3,4,5] and not list(subrings(N,dual))
            assert p == (3,4,5,5,60) and (3,1) in dict(orbits(p,casimir(N),N,d))


def integral_window():
    window = {1:{1}}
    for r in range(2,7):
        tables = reconstruct(r,window)
        window[r] = {t[0] for t in tables.values()}
        assert window[r] == expected[r]
        neutral_data(r,tables)
    singleton_cases(tables)
    return reconstruct(7,window)


def singleton_cases(six):
    """Neutral rank six. Test the same compressed S bounds on its rank-seven extension."""
    kept = []
    for D,d,dual,p,N in six.values():
        if isqrt(D)**2 == D:
            continue
        b,w = zip(*orbits(p,casimir(N),N,d))
        h = dict(fixed_lines(d,N,singleton=True))
        if next(admissible_rows(D,d,b,w,h,singleton=True),None) is None:
            continue
        kept.append((D,sum(i == s for i,s in enumerate(dual))))
        sub = {sum(d[i]**2 for i in B) for B in subrings(N,dual)}
        if D == 6:
            assert d.count(1) == 6
        elif D == 12:
            assert sorted(d) == [1]*4+[2,2]
            x,y = [i for i,t in enumerate(d) if t==2]
            if not N[x][x][x]:
                x,y = y,x
            stab = [i for i,t in enumerate(d) if t==1 and N[i][x][x]]
            other = [i for i,t in enumerate(d) if t==1 and i not in stab]
            assert len(stab)==2 and N[x][x]==N[y][y]
            assert tuple(int(i in stab+[x]) for i in range(6))==N[x][x]
            assert tuple(int(i in other+[y]) for i in range(6))==N[x][y]
        elif D == 24:
            assert sorted(d) == [1]*4+[2,4] and sub == {2,4,8}
        elif D == 60:
            assert sorted(d) == [1,1,2,2,5,5] and sub == {2,10}
            assert p == (4,4,5,5,12,60)
            assert dict(zip(b,w))[12,1] == tuple(x if x<5 else -1 for x in d)
        else:
            assert D==168 and not sub and p==(3,4,7,7,8,168)
            assert sorted(d)==[1,3,3,6,7,8] and (3,1) in b
    print("Singleton extensions, neutral dimension and self-dual count",sorted(kept))
    assert sorted(kept)==[(6,2),(12,4),(12,6),(24,6),(60,4),(60,6),(168,4)]



def psd(M):
    """Integer Schur complements, allowing zero pivots."""
    while M:
        a,*w = M[0]
        if a < 0 or (not a and any(w)):
            return False
        if a:
            M = [[a*t-x*y for t,y in zip(row[1:],w)] for x,row in zip(w,M[1:])]
        else:
            M = [row[1:] for row in M[1:]]
    return True

def rotations(p,N,h,m,f,w,A,R):
    """D times the orbit form for (p-1) times the real p-th rotation."""
    b,D = p-1,f[0]
    J = range(len(f))
    a = [g*(D//k) for g,k in zip(m,f)]
    den = lcm(*m)
    power = [B[x] if p==2 else [dot(B[x],c) for c in zip(*B)] for x,B in enumerate(N)]
    # Entries from prime-to-p orbits are prescribed. Start the rest at the vacuum.
    idx = sorted(J, key=lambda i: (f[i]%p == 0, i!=0, f[i], i))

    def possible(i,B):
        if f[i]%p:
            yield tuple(b*v for v in A[i])
            return
        cuts = [dot(z,R[i]) for z in power]

        def accept(v,y):
            if sum(t*t*(den//g) for t,g in zip(v,m)) > m[i]*den*(b*D)**2:
                return False
            if any(y[j]!=b*w[i][j] for j,k in h.items() if k==p):
                return False
            if p==3 and any(y[j]!=b*R[i][j] for j,k in h.items() if k==2):
                return False
            return True

        if i==0:
            # Directly enumerate the ordinary indicators or their real traces.
            opts = [range(-c,b*c+1,p) if j else (b,) for j,c in enumerate(cuts)]
            for y in product(*opts):
                v = tuple(dot(z,y)*(D//k) for z,k in zip(w,f))
                if any(t%a[j] or (j in B and t!=B[j][i]) for j,t in enumerate(v)):
                    continue
                if any(sum(v[k]//m[k]*w[k][j] for k in J)!=D*y[j] for j in I):
                    continue
                if accept(v,y):
                    yield v
            return

        opts = []
        for j in J:
            if j == i:
                continue
            if j in B:
                opts.append((B[j][i],))
            else:
                step = lcm(a[i],a[j],p*(D//f[i]),p*(D//f[j]))
                lim = isqrt(m[i]*m[j]*(b*D)**2)//step
                opts.append(range(-lim*step,lim*step+1,step))
        for u in product(*opts):
            v = u[:i] + (b*D*m[i]-sum(u),) + u[i:]
            if v[i]%a[i]:
                continue
            z = [sum(v[k]//m[k]*w[k][j] for k in J) for j in I]
            if any(x%D or (x//D+c)%p or x < -D*c or x>b*D*c for x,c in zip(z,cuts)):
                continue
            if accept(v,[x//D for x in z]):
                yield v

    def rec(B):
        if len(B)==len(idx):
            yield tuple(B[i] for i in J)
            return
        i = idx[len(B)]
        for v in possible(i,B):
            assert sum(v)==b*m[i]*D and all(v[j]==B[j][i] for j in B)
            yield from rec(B|{i:v})
    yield from rec({})

def joint_moments(table,count):
    D,d,dual,profile,N = table
    h = dict(fixed_lines(d,N))
    blocks,sums = zip(*orbits(profile,casimir(N),N,d))
    m = (1,)+tuple(k for q,k in blocks)
    f = (D,)+tuple(q for q,k in blocks)
    w = (d,*sums)
    J = range(len(f))

    def compatible(A,V,Z):
        # Test only the first pair of inequalities, at both signs.
        return all(psd([[2*(D*m[i]*(i==j)+s*V[i][j])+e*(Z[i][j]+2*s*A[i][j])
                         for j in J] for i in J]) for s in (1,-1) for e in (-1,2))

    found = False
    for r in admissible_rows(D,d,blocks,sums,h):
        A = [(1,)+tuple(k*D//q for q,k in blocks)]+[
            (m[i]*D//f[i],)+tuple(k*x for x,k in zip(v,m[1:]))
            for i,(v,y) in enumerate(r,1)]
        assert all(A[i][j]==A[j][i] for i in J for j in J)
        R = [(1,0,0,0,0,0,0)]+[y for v,y in r]
        count[0] += 1
        third = list(rotations(3,N,h,m,f,w,A,R))
        if not third:
            continue
        for V in rotations(2,N,h,m,f,w,A,R):
            for Z in third:
                count[1] += 1
                if compatible(A,V,Z):
                    found = True
                    count[2] += 1
    return found



def obstruction(D,d,dual,p,N):
    """Check the numerical input to the extra cases and the central lift argument."""
    b,w=zip(*orbits(p,casimir(N),N,d))
    h=dict(fixed_lines(d,N))
    expected={240:(9,[2,6,6],[3,20,20],[2,6,6]),
              560:(15,[2,2,10],[5,5,16],[2,2,15])}
    x,fixed,common,residual=expected[D]
    g=d.index(1,1)
    assert p.count(D)==1 and h=={g:2} and p.count(4)==2
    assert sorted(d[j] for j in R if N[g][j][j])==fixed
    assert sorted(d[j] for j in I if not N[g][j][j])==[1,1,x,x]
    assert all(v[g]==(-m if f==4 else m) for (f,m),v in zip(b,w))
    for sol in admissible_rows(D,d,b,w,h):
        r=[v for z,v in sol]
        assert all(v[g]%m==0 for (f,m),v in zip(b,r))
        n=[v[g]//m for (f,m),v in zip(b,r)]
        assert max(n)==1
        assert sorted(f for (f,m),k in zip(b,n) for _ in range(k*m))==common
        l=[k-int(f==4) for (f,m),k in zip(b,n)]
        rem=[sum(k*(v[j]-y[j]) for k,v,y in zip(l,w,r)) for j in I]
        assert rem[g]==2 and rem[0]==0 and min(rem)>=0
        assert max(rem[:g]+rem[g+1:])==1
        assert sorted(d[j] for j in R if j!=g and rem[j])==residual
    if D==240:
        u,v=[j for j in R if d[j]==6]
        assert sorted(d[j] for j in I for _ in range(N[u][v][j]))==[9]*4
    else:
        u=d.index(10)
        assert N[u][dual[u]][u]==0
        assert all(m==1 and sorted(v[j] for j in R if d[j]==15)==[-1,1]
                   for (f,m),v in zip(b,w) if f==4)


def ordered(table):
    """Put a reconstructed table in nondecreasing order of dimension."""
    D,d,dual,p,N = table
    q = sorted(I,key=d.__getitem__)
    return D,tuple(d[j] for j in q),tuple(q.index(dual[j]) for j in q),p,relabel(N,q)


def identify(candidates):
    """Match to constructed models directly. No census or catalogue file is read."""
    models = labelled()
    count = [0,0,0]
    matched, excluded = {}, {}
    # The following labels are for cross-reference only. The exclusions are
    # tested on the reconstructed tables, using dimension and duality.
    names = {(96,7):37, (112,7):43, (112,5):44, (136,7):51,
             (156,5):56, (160,7):58, (160,5):59, (7224,7):184}
    for key, table in candidates.items():
        if not joint_moments(table,count):
            continue
        D,d,dual,p,N = ordered(table)
        selfdual = sum(j == dual[j] for j in I)
        assert key == can(d,N)
        possibilities = [i for i,M in models.items() if
                         all(dot(M[j][k],d) == d[j]*d[k] for j,k in product(I,repeat=2))
                         and key == can(d,M)]
        if possibilities:
            i, = possibilities
            assert i not in matched
            matched[i] = D
            if i == 93:
                assert not list(subrings(N,dual))
        else:
            pair = (D,selfdual)
            assert pair not in excluded
            excluded[pair] = (D,d,dual,p,N)
            if D in (240,560):
                assert any(D % a for a in d)
                obstruction(D,d,dual,p,N)
            else:
                assert pair in names
    print("Models of even commutative candidates", sorted(matched))
    print("Remaining pairs (dimension, self-dual count)", sorted(excluded))
    print("S forms, triples, triples after the joint inequalities",count)
    assert count == [104,1245,101]
    assert sorted(matched) == [3,5,7,9,12,21,22,24,27,49,93]
    assert set(excluded) == set(names) | {(240,7),(560,7)}
    details({names[t]:excluded[t] for t in names})


def details(tables):
    # Small subcategories, cyclic quotients and central labels for the eight exclusions
    for i,(D,d,dual,p,N) in tables.items():
        if i in (37,43,44,58,59):
            assert d.count(1) == 2 and p.count(D) == 1
            a = [r.index(1) for r in N[1]]
            q = sorted([d[j] for j in I if a[j] > j] +
                       [d[j]//2 for j in I if a[j] == j for _ in range(2)])
            h,k = {96:(3,5),112:(7,1),160:(5,3)}[D]
            assert q == [1]*h+[h]*k
            assert sorted(d[j] for j in I if a[j] > j) == [1,h]
        if i in (51,56,184):
            (f,k),w = max(orbits(p,casimir(N),N,d))
            a = D//f
            assert k == (2 if i == 51 else 1) and p.count(f) == k
            assert w[:-k] == tuple(k*x for x in d[:-k]) and min(d[-k:]) >= a
            assert all(g in (f,D) or (D//g)**2 > D for g in p)
            B = tuple(range(7-k))
            subs = list(subrings(N,dual))
            assert B in subs and all(a0 == B or sum(d[j]**2 for j in a0) % a for a0 in subs)
            assert (D,7-k,sum(z*z for z in d[:-k]),a,k) in (
                (136,5,8,8,2),(156,6,12,12,1),(7224,6,168,42,1))
        print("Exclusion data verified for table", i, "of dimension", D)


def inventory_tensors():
    """Build all 22 weakly integral tensors for the catalogue verifier."""
    out = {f"I{i}":M for i,M in labelled().items()}
    def tensor(f):
        return [[[terms.count(k) for k in I] for terms in
                 [f(min(i,j),max(i,j)) for j in I]] for i in I]
    def ty(i,j):
        if j < 6: return [(i+j)%6]
        return [6] if i < 6 else list(range(6))
    out["W12"] = tensor(ty)
    for e in (0,1):
        def paired(i,j):
            if j == 6:
                return [0,1,2,3,4,4,5,5] if i == 6 else [6]*(1+(i >= 4))
            if j < 4:
                return [(i+j+e*(i//2)*(j//2))%2 + 2*((i//2+j//2)%2)]
            if i < 4: return [4+(i//2+j)%2]
            return [0,1,4] if i == j else [2,3,5]
        out[("W24p","W24m")[e]] = tensor(paired)
        def orbit(a):
            return [0,1] if a % 7 == 0 else [1+min(a%7,(-a)%7)]
        def seven(i,j):
            if i == 0: return [j]
            if i == 1: return [0] if j == 1 else [j] if j < 5 else [11-j]
            if j < 5: return orbit(i-j)+orbit(i+j-2)
            if i < 5: return [5,6]
            return [(i+j+e)%2,2,3,4]
        out[("W28","W28t")[e]] = tensor(seven)
    return out

if __name__ == "__main__":
    identify(integral_window())
