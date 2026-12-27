"""Reconstruct and verify the example lists independently of any census.

Order by maximum multiplicity and global Frobenius-Perron dimension.
The Perron root comparisons are certified over the rationals.
"""
from itertools import product, permutations
from fractions import Fraction as Q
from collections import Counter
from pathlib import Path
from math import gcd, isqrt
from model_rules import (integral_models, weak_models, dual, eye, mm, summands)

I = range(8)
ID = eye(8)


def validate(R):
    assert len(R) == 8 and R[0] == ID
    assert all(len(M) == 8 and all(len(v) == 8 and min(v) >= 0 and
               all(type(x) is int for x in v) for v in M) for M in R)
    star = dual(R)
    lines = [i for i in I if R[i][star[i]] == ID[0]]
    for i in I:
        assert R[i][0] == ID[i] and star[star[i]] == i
        assert [R[i][j][0] for j in I] == ID[star[i]]
        assert [list(v) for v in zip(*R[i])] == R[star[i]]
        for j in I:
            assert R[i][j] == [R[star[j]][star[i]][star[k]] for k in I]
            M = mm(R[j], R[i])
            S = [(k, a) for k, a in enumerate(R[i][j]) if a]
            assert all(M[u][v] == sum(a*R[k][u][v] for k, a in S)
                       for u in I for v in I)
    adj = {x for i in I for x in summands(R, i, star[i])}
    while True:
        old = len(adj)
        adj.update({x for i in adj for j in adj for x in summands(R, i, j)})
        if len(adj) == old:
            break
    return dict(dual=star, invertibles=lines,
                commutative=all(R[i][j] == R[j][i] for i in I for j in I),
                adjoint=sorted(adj), mu=max(max(map(max, M)) for M in R))



from model_rules import graded_irrational, ungraded_irrational
from math import comb
import json
import re

BASE = Path(__file__).resolve().parent.parent
STEP = 10**8


def index(R, star):
    W = [[0]*8 for j in range(5)]
    for i in I:
        v = ID[0]
        for j in range(1, 5):
            v = mm([v], R[i])[0]
            for k in I:
                W[j][k] += v[k]
    return (sum(x*x for x in W[2])+
            sum(3*W[3][i]+4*W[4][i] for i in I if i == star[i]))


def trim(f):
    while f and not f[-1]:
        f.pop()
    return f


def divrem(f, g):
    v = list(f)
    q = [0]*max(0, len(f)-len(g)+1)
    while len(v) >= len(g):
        n = len(v)-len(g)
        q[n] = Q(v[-1], g[-1])
        for j, a in enumerate(g):
            v[n+j] -= a*q[n]
        trim(v)
    return q, v


def common(f, g):
    while g:
        f, g = g, divrem(f, g)[1]
    return [Q(x, f[-1]) for x in f]


def poly(C):
    # Square-free part of the characteristic polynomial in increasing order.
    p = ID
    t = []
    f = [1]
    for j in range(1, 9):
        p = mm(p, C)
        t.append(sum(p[i][i] for i in I))
        a = -sum(q*r for q, r in zip(f, reversed(t)))
        assert a % j == 0
        f.append(a//j)
    f.reverse()
    h, v = divrem(f, common(f, [i*f[i] for i in range(1, len(f))]))
    assert not v and all(x.denominator == 1 for x in h)
    return list(map(int, h))


def evaluate(f, v):
    y = Q(0)
    for x in reversed(f):
        y = y*v+x
    return y


def global_dim(R, star):
    """Return a tiny rational interval and square-free polynomial for D."""
    # M is strictly positive by rigidity. Its Perron vector is the
    # dimension vector, on which the Casimir C has eigenvalue D.
    M = [[sum(R[i][j][k] for i in I) for k in I] for j in I]
    assert min(map(min, M)) > 0
    c = [sum(R[i][star[i]][k] for i in I) for k in I]
    C = [[sum(c[i]*R[i][j][k] for i in I) for k in I] for j in I]
    v = [1]*8
    for _ in range(64):
        v = [sum(a*b for a, b in zip(row, v)) for row in M]
    bounds = [Q(sum(a*b for a, b in zip(row, v)), v[i]) for i, row in enumerate(C)]
    s = round(min(bounds)*STEP)
    lo, hi = Q(s-1, STEP), Q(s+1, STEP)
    assert lo < min(bounds) <= max(bounds) < hi
    f = poly(C)
    # The root in (lo,hi) is unique, and there is no larger root.
    assert evaluate(f, lo) < 0 < evaluate(f, hi)
    assert all(sum(comb(i, j)*f[i]*lo**(i-j) for i in range(j, len(f))) > 0
               for j in range(1, len(f)))
    return s, f


def build():
    families = ("integral", "strictly weakly integral", "graded irrational",
                "ungraded irrational")
    group = [integral_models, weak_models, graded_irrational,
             ungraded_irrational]
    records, roots = {}, {}
    for name, method in zip(families, group):
        for key, R in method():
            data = validate(R)
            data["recognition"] = index(R, data["dual"])
            s, f = global_dim(R, data["dual"])
            if s in roots:
                g = common(f, roots[s])
                assert evaluate(g, Q(s-1, STEP)) < 0 < evaluate(g, Q(s+1, STEP))
                roots[s] = g
            else:
                roots[s] = f
            assert key not in records
            records[key] = dict(key=key, family=name, **data, scale=s,
                                dimension_polynomial=f, N=R)
    assert len(records) == len(set(x["recognition"] for x in records.values()))
    assert all(b-a > 2 for a, b in zip(sorted(roots), sorted(roots)[1:]))
    known = sorted(records.values(), key=lambda x: (x["mu"], x["scale"], x["family"], x["key"]))
    for i,x in enumerate(known):
        x['number'] = str(i+1)
    assert len(known) == 134
    pending = []
    assert max(x['scale'] for x in known if x['key'] not in ('R15','R')) < 4700*STEP
    c = Counter((x['family'], len(x['adjoint']) == 8) for x in known)
    assert c == {(families[0], False): 18, (families[0], True): 21,
                 (families[1], False): 7, (families[2], False): 29,
                 (families[3], True): 59}
    return known, pending


from table_dimensions import targets


def irreducible_mod(f, p):
    def rem(u, v):
        u = trim([a%p for a in u])
        while len(u) >= len(v):
            k = len(u)-len(v)
            b = u[-1]*pow(v[-1], -1, p)
            for j, a in enumerate(v):
                u[j+k] = (u[j+k]-b*a)%p
            trim(u)
        return u

    x = [0,1]
    for _ in range((len(f)-1)//2):
        xp = [0]*(p*(len(x)-1)+1)
        xp[::p] = x
        x = rem(xp, f)
        u = [a%p for a in f]
        v = x+[0,0]
        v[1] -= 1
        v = rem(v,f)
        while v:
            u,v = v,rem(u,v)
        if len(u)>1:
            return False
    return True


def certify_minimal(h, label, lo, hi):
    extra = {'2L_9': [-6,1], 'nL_9': [45,-15,1],
             'L_{16}': [-1024,384,-40,1]}
    f, r = divrem(h,extra.get(label,[1]))
    assert not r and f[-1]==1 and all(q.denominator==1 for q in f)
    f = list(map(int,f))
    assert evaluate(f,lo)<0<evaluate(f,hi)
    if len(f)==2 or any(irreducible_mod(f,p) for p in
            (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83)):
        return f
    # For the biquadratic fields test factors of degrees 1 and 2.
    # All roots of the Casimir are positive by semisimplicity.
    assert len(f)==5 and f[0]>0
    for c in range(1,isqrt(f[0])+1):
        if f[0]%c:
            continue
        d = f[0]//c
        assert evaluate(f,c) and evaluate(f,d)
        # (X^2-aX+c)(X^2-bX+d)
        t = f[3]**2-4*(f[2]-c-d)
        if t>=0 and isqrt(t)**2==t:
            for u in (isqrt(t),-isqrt(t)):
                assert (-f[3]+u)*d+(-f[3]-u)*c != -2*f[1]
    return f


def check_expression(label, item):
    # Show that the two monic polynomials have the same largest root.
    # The interval has one simple root for the ring polynomial.
    # Reduce the target polynomial to square-free form as well.
    f = [-int(label), 1] if label.isdigit() else targets()[label]
    df = [i*f[i] for i in range(1, len(f))]
    g, rem = divrem(f, common(f, df))
    assert not rem
    x = item['scale']
    lo, hi = Q(x-1, STEP), Q(x+1, STEP)
    h = common(g, item['dimension_polynomial'])
    assert evaluate(h, lo) < 0 < evaluate(h, hi), (label, x)
    m = certify_minimal(h, label, lo, hi)
    item.update(minimal_polynomial=m, degree=len(m)-1, norm=abs(m[0]))
    assert all(sum(comb(i, j)*g[i]*lo**(i-j) for i in range(j, len(g))) > 0
               for j in range(1, len(g))), (label, x)


def integral_vertices(R):
    """Certify which simple dimensions are integers by Perron bounds."""
    M = [[sum(R[i][j][k] for i in I) for k in I] for j in I]
    v = [1]*8
    for _ in range(64):
        v = [sum(a*b for a, b in zip(row, v)) for row in M]
    good = set()
    for i in I:
        ratios = [Q(sum(x*y for x, y in zip(row, v)), h)
                  for row, h in zip(R[i], v)]
        a, b = min(ratios), max(ratios)
        if a//1+1 > b and a % 1:
            continue
        k = round(a)
        f = poly(R[i])
        assert evaluate(f, k) == 0
        assert all(sum(comb(l, j)*f[l]*k**(l-j) for l in range(j, len(f))) > 0
                   for j in range(1, len(f)))
        good.add(i)
    return good


def generated(R, star, i):
    group = {0, i, star[i]}
    while True:
        bigger = group | {z for x in group for y in group for z in summands(R, x, y)}
        if group == bigger:
            return group
        group = bigger


def subcategories(known, pending):
    fib, other, simple = [], [], []
    for item in known+pending:
        R, star, name = item['N'], item['dual'], item['number']
        ints = integral_vertices(R)
        P = {i for i in range(1, 8) if len(generated(R, star, i)) < 8}
        if not P:
            simple.append(name)
        if any(R[i][i] == [int(k in (0, i)) for k in I] for i in range(1, 8)):
            assert P-ints
            fib.append(name)
        elif P-ints:
            other.append(name)
    assert fib == '10 11 16 21 22 35 37 38 39 40 53 66 67 80 81 82 83 88 103 112 118 130 131'.split()
    assert other == ('6 8 23 24 25 26 27 28 29 30 36 59 60 61 62 64 65 78 79 '
                     '87 106 107 108 109 110 111 113 115').split()
    assert simple == '48 71 75 76 77 90 95 100 101 102 117 121 122 123 124 128 129 133'.split()


def gradings(known, pending):
    # Left cosets of the adjoint basis give the finest possible
    # grading, once multiplication is verified on the quotient.
    cases = ('integral','strictly weakly integral','graded irrational')
    numbers = Counter()
    for x in known+pending:
        R, H = x['N'], x['adjoint']
        sets = [sorted({k for a in H for k in summands(R,a,i)}) for i in I]
        blocks = sorted({tuple(s) for s in sets})
        assert all(sets[j]==sets[i] for i in I for j in sets[i])
        assert all(i in sets[i] for i in I)
        ind = [blocks.index(tuple(s)) for s in sets]
        r = len(blocks)
        U = [[ind[summands(R,s[0],t[0])[0]] for t in blocks] for s in blocks]
        assert all(ind[k]==U[ind[i]][ind[j]] for i in I for j in I
                   for k in summands(R,i,j))
        assert all(sorted(row)==list(range(r)) for row in U)
        assert all(U[i][U[j][k]]==U[U[i][j]][k] for i,j,k in product(range(r),repeat=3))
        binary = [sum(len(b) for b,t in zip(blocks,v) if not t)
                  for v in product(range(2),repeat=r)
                  if any(v) and all(v[U[i][j]]==v[i]^v[j] for i in range(r) for j in range(r))]
        x['grading'] = dict(components=list(map(list,blocks)), group=U,
                            C2_neutral_ranks=sorted(binary))
        if r==1:
            assert not binary
            continue
        assert binary
        a = cases.index(x['family'])
        kind = r if r!=4 or len(binary)==1 else 22
        numbers[a,kind]+=1
        numbers[a,'comm']+=int(x['commutative'])
        for k in set(binary):
            numbers[a,'rank',k]+=1
    for a,(u,c,b) in enumerate([((13,0,0,5),13,(11,2,4,1)),
                                ((4,1,2,0),5,(2,1,5,1)),
                                ((27,1,1,0),18,(26,1,2,0))]):
        assert tuple(numbers[a,g] for g in (2,4,22,8))==u
        assert numbers[a,'comm']==c
        assert tuple(numbers[a,'rank',k] for k in range(4,8))==b


def annotated():
    known, pending = build()
    subcategories(known, pending)
    gradings(known, pending)
    from thirteenrows import candidates
    for key, tensor in candidates():
        check = validate(tensor)
        assert check['mu'] == int(key[8:10])
        assert all(len(generated(tensor, list(range(8)), i)) == 8 for i in range(1, 8))
        assert tensor[1][1][1] == (2 if '10' in key else int(key.endswith('R')))
        assert index(tensor, list(range(8))) == {
            'thirteen10C':644367, 'thirteen10R':644376,
            'thirteen16C':868987, 'thirteen16R':868996}[key]
    labels = set()
    for items, file in [(known, 'models'), (pending, 'pending')]:
        lines = [r for r in (BASE/(file+'.tex')).read_text(encoding='utf8').splitlines()
                 if ' % @ring ' in r]
        assert len(items) == len(lines)
        for item, row in zip(items, lines):
            row, key = row.split(r'\\ % @ring ')
            number, mu, d, k, pair, model, ref = row.split(' & ')
            assert key == item['key']
            assert number == item['number']+('' if item['commutative'] else r'$^\dagger$')
            assert int(mu) == item['mu'] and int(k) == item['recognition']
            assert pair == '$%d,%d$' % (len(item['invertibles']), len(item['adjoint']))
            assert d[0] == d[-1] == '$' and model and ref
            label = d[1:-1]
            check_expression(label, item)
            if not label.isdigit():
                labels.add(label)
            item.update(D_tex=label, model_tex=model, reference_tex=ref)
    assert labels == set(targets())
    assert sum(i['commutative'] for i in known) == 99
    assert Counter(i['degree'] for i in known)=={1:46,2:62,3:6,4:17,6:2,8:1}
    assert Counter(i['degree'] for i in pending)=={}
    assert Counter(i['degree'] for i in known if i['norm']%2)=={2:7,3:3,4:4,6:2,8:1}
    assert [i['number'] for i in known if i['degree']==6]==['40','71']
    return dict(rank=8, unit=0,
                convention='N[i][j][k] is the coefficient of basis k in i times j.',
                ordering='Maximum multiplicity mu, then FP dimension D, within each list.',
                dimension='D is the largest real root of dimension_polynomial (coefficients in ascending order). abs(D * 10^8 - scale) < 1.',
                recognition='kappa is defined by equation (1.1) of the manuscript.',
                realized=known, unresolved=pending)


def export():
    """Optional regeneration from the constructors and the printed rows."""
    obj = annotated()
    rows = []
    for key, group in obj.items():
        if key in ('realized', 'unresolved'):
            data = '[\n'+',\n'.join(json.dumps(d, separators=(',', ':'))
                                    for d in group)+'\n]'
        else:
            data = json.dumps(group)
        rows.append(json.dumps(key)+': '+data)
    (BASE/'rank8-rings.json').write_text('{\n'+',\n'.join(rows)+'\n}\n', encoding='utf8')


def order_seven():
    # Independent exact HI matrix for No. 77. The GP process must both finish
    # the identities and produce no diagnostic on stderr.
    import subprocess
    p = subprocess.run(['gp', '-fq', str(Path(__file__).with_suffix('.gp'))],
                       stdin=subprocess.DEVNULL, capture_output=True, check=True, text=True)
    assert not p.stderr, p.stderr
    assert p.stdout.splitlines() == [
        'C7: E1-E4, boundary and 2401 cubic identities verified.'], p.stdout


def run():
    order_seven()
    obj = annotated()
    assert obj == json.loads((BASE/'rank8-rings.json').read_text(encoding='utf8'))
    print('Inventory: 134 realized (99 commutative, 35 noncommutative), 0 unresolved listed candidates')
    print('All 134 based tensors, dimensions, order and distinct kappa values verified.')
    print('Realized by maximum multiplicity:', sorted(Counter(x['mu'] for x in obj['realized']).items()))


if __name__ == '__main__':
    run()
