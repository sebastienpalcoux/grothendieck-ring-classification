"""Exact rank certificate for the even part, with the ordering of the central table."""
import json
from math import gcd, isqrt
from pathlib import Path

P = 61
def inv(a): return pow(a % P, -1, P)
root = 2
assert pow(root, 30, P) == P-1 and pow(root,20,P)!=1 and pow(root,12,P)!=1
z=pow(root,12,P)
s=(1+2*(z+inv(z)))%P
assert s*s%P==5
phi=(1+s)*inv(2)%P
def vacuum_entry(restriction, sqrt5):
    p, h, v, z = restriction
    phi = (1 + sqrt5) * inv(2) % P
    dimensions = [1, 1+3*phi, 1+3*phi, 2+3*phi, 2+3*phi, 3+6*phi, 8+12*phi]
    multiplicities = (p, v, v, z, z, v+z, h)
    return sum(m*d for m, d in zip(multiplicities, dimensions)) * inv(540+240*sqrt5) % P

# name, exponent of zeta_60, restriction tuple
rows=[]
def add(tag,ks,tuple_):rows.extend((tag,k,tuple_) for k in ks)
for name,R in zip(('1','Q','B','C','Y'),[(1,0,0,0),(1,8,2,2),(2,7,2,1),(1,5,1,2),(0,1,0,1)]):
    add(name,[0],R)
add('I',[15,15,45,45],(0,7,1,2))
for k in (0,12,48):
    add('a',[k],(0,1,0,0)); add('A',[k],(0,5,1,1))
for k in (24,36):
    add('c',[k],(0,3,1,1)); add('K',[k],(0,9,2,2))
add('d',[20,40,8,8,32,32,28,28,52,52],(0,4,1,1))

def norm_solutions(weights, residual):
    """Enumerate the integer points on the row-norm ellipsoid."""
    if not weights:
        if residual == 0:
            yield ()
        return
    weight = weights[0]
    bound = isqrt(residual // weight)
    for x in range(-bound, bound + 1):
        for tail in norm_solutions(weights[1:], residual - weight*x*x):
            yield (x,) + tail


def cubic_character(pattern):
    a, b, c, u, v, w, x = pattern
    return ((1, -1, 0, 0, 0) + (0,) * 4 + (a, -a, b, -b, b, -b, c, c, c, c, u, v)
            + (w,) * 4 + (x,) * 4)


def recover_cubic_character(twist):
    # An independent row search using Galois signs, support and the norm.
    candidates = [cubic_character(p) for p in norm_solutions((2, 4, 4, 1, 1, 4, 4), 43)]
    assert len(candidates) == 9448
    counts = []
    for exponent in (1, 7, 11):
        # Three different reductions of the cyclotomic equations mod 61.
        xi = pow(root, exponent, P)
        fifth = pow(xi, 12, P)
        sqrt5 = (1 + 2*(fifth + inv(fifth))) % P
        vacuum = [vacuum_entry(r, sqrt5) for _, _, r in rows]
        moment = [q*pow(xi, k, P) % P for q, (_, k, _) in zip(vacuum, rows)]
        rhs = pow(xi, -twist, P)
        candidates = [v for v in candidates
                      if sum(x*y for x, y in zip(v, vacuum)) % P == 0
                      and sum(x*y for x, y in zip(v, moment)) % P == rhs]
        counts.append(len(candidates))
    assert counts == ([9, 1, 1] if twist == 20 else [9, 2, 1])
    return candidates[0]


w_plus = recover_cubic_character(20)
w_minus = recover_cubic_character(40)

N=len(rows);assert N==29
buckets={}; stages=[]
def adjoin(buckets, v):
    v=[x%P for x in v]
    for j in sorted(buckets):
        k=v[j]
        v=[(a-k*b)%P for a,b in zip(v,buckets[j])]
    if any(v):
        j=next(i for i,x in enumerate(v) if x)
        d=inv(v[j]);buckets[j]=[x*d%P for x in v]

def seven(index, tag, k, R):
    p,h,v,z=R;b=(p+v-z)*inv(4)%P;c=(p-h+v+3*z)*inv(5)%P
    q=vacuum_entry(R,s); q1=(p-c-2*b-q)%P # S m=m
    y=b-c+int(tag in ('C','Y'))-int(tag=='B')
    return [q,q1,b,c,y,w_plus[index]*inv(3*s),w_minus[index]*inv(3*s)]

U=[seven(i,*row) for i,row in enumerate(rows)]
distinguished_labels = (0, 1, 2, 3, 4, 19, 20)
for j,idx in enumerate(distinguished_labels):
    adjoin(buckets, [int(i==idx) for i in range(N)])
    for n in [0]+[a for a in range(60) if gcd(a,60)==1]:
        adjoin(buckets, [U[i][j]*pow(root,k*n,P) for i,(_,k,_) in enumerate(rows)])
    stages.append(len(buckets))
print('Cumulative even ranks modulo 61:',stages)
assert stages == [10, 16, 19, 20, 20, 23, 23]


def verify_alternative_basis():
    # Keep the smaller label in each charge pair. In these coordinates the
    # charge-even space has one row for each orbit.
    dual_pairs = ((5, 6), (7, 8), (21, 22), (23, 24), (25, 26), (27, 28))
    omitted = {b for _, b in dual_pairs}
    representatives = [i for i in range(N) if i not in omitted]
    basis = (
        (0, (0, 1, 7, 11, 13, 17, 19, 23, 29)),
        (2, (0, 1)),
        (3, (0, 1, 7, 13, 19)),
        (19, (0, 1, 7)),
    )
    columns = []
    for label, exponents in basis:
        source = distinguished_labels.index(label)
        columns.append([int(i == label) for i in representatives])
        for n in exponents:
            columns.append([U[i][source] * pow(root, n*rows[i][1], P) % P
                            for i in representatives])
    assert len(representatives) == len(columns) == 23

    matrix = [list(row) for row in zip(*columns)]
    determinant = 1
    for k in range(23):
        pivot = next(i for i in range(k, 23) if matrix[i][k])
        if pivot != k:
            matrix[k], matrix[pivot] = matrix[pivot], matrix[k]
            determinant = -determinant
        diagonal = matrix[k][k]
        determinant = determinant * diagonal % P
        for i in range(k+1, 23):
            factor = matrix[i][k] * inv(diagonal) % P
            matrix[i] = [(a - factor*b) % P for a, b in zip(matrix[i], matrix[k])]
    assert determinant == 29
    print('Alternative four-column charge-even basis: determinant 29 modulo 61.')


verify_alternative_basis()


def verify_vacuum_span():
    """Check the vacuum-column construction and all pairings on its resulting basis."""
    exponents = [0] + [n for n in range(60) if gcd(n, 60) == 1]
    twists = [pow(root, k, P) for _, k, _ in rows]

    def unit(label):
        return [int(i == label) for i in range(N)]

    def twist_power(column, exponent):
        return [v*pow(t, exponent, P) % P for v, t in zip(column, twists)]

    # The vacuum, rational B-column and canonical induction vector suffice.
    vacuum_columns = [[vacuum_entry(restriction, radical) for _, _, restriction in rows]
                      for radical in (s, -s)]
    b_column = [(p + v - z)*inv(4) % P for _, _, (p, h, v, z) in rows]
    induction = [restriction[0] for _, _, restriction in rows]
    generators = [
        (unit(0), vacuum_columns[0]), (unit(1), vacuum_columns[1]),
        (unit(2), b_column), (induction, induction),
        (b_column, unit(2)), (twist_power(b_column, 1), twist_power(b_column, -1)),
    ]
    for j, vacuum in enumerate(vacuum_columns):
        for n in exponents:
            if n == 0:
                image = unit(j)
            else:
                conjugate = 1-j if n % 5 in (2, 3) else j
                image = twist_power(vacuum_columns[conjugate], -pow(n, -1, 60))
            generators.append((twist_power(vacuum, n), image))

    basis = {}
    selected = []
    for shifted in (False, True):
        for v, image in generators:
            source = twist_power(v, -1) if shifted else v
            old_rank = len(basis)
            adjoin(basis, source)
            if len(basis) > old_rank:
                selected.append((shifted, source, image))
        assert len(basis) == (23 if shifted else 20)

    powers = set(exponents) | {n-1 for n in exponents}
    assert {n % 15 for n in powers} == set(range(15)) - {5, 9}
    phases = sorted(set(twists))
    evaluations = {}
    for n in powers:
        adjoin(evaluations, [pow(t, n, P) for t in phases])
    assert len(evaluations) == len(phases) == 13
    plus, minus = twist_power(b_column, 1), twist_power(b_column, -1)
    assert [(x+y)*inv(2) % P for x, y in zip(plus, minus)] == [
        (int(j in (0,1)) + 3*int(j == 2) - int(j == 4))*inv(4) % P for j in range(N)
    ]

    # Compare with the target only after the spanning vectors and their
    # known images have been constructed. These are plain bilinear products.
    datum = json.loads((Path(__file__).with_name('modular_datum.json')).read_text())
    from modular_datum import entry
    keys = [sum(a * pow(root, k, P) for k, a in enumerate(entry(key))) * inv(60) % P
            for key in datum['entry_key']]
    matrix = [[keys[datum['lower_triangle'][max(i,j)][min(i,j)]] for j in range(N)]
              for i in range(N)]

    def dot(v, w):
        return sum(x*y for x, y in zip(v, w)) % P

    # Omitting the induction vector leaves its codimension-one complement.
    h = [(int(j in (9, 10)) - int(j == 3)) % P for j in range(N)]
    assert [dot(row, h) for row in matrix] == h
    assert twist_power(h, 1) == h
    reduced, unshifted = {}, {}
    for v, _ in generators:
        if v == induction:
            continue
        assert dot(v, h) == dot(twist_power(v, -1), h) == 0
        adjoin(unshifted, v)
        adjoin(reduced, v)
        adjoin(reduced, twist_power(v, -1))
    assert len(unshifted) == 19 and len(reduced) == 22

    for shift_v, v, image_v in selected:
        mv = [dot(row, v) for row in matrix]
        for shift_w, w, image_w in selected:
            if shift_v and shift_w:
                value = dot(image_v, twist_power(image_w, 1))
            elif shift_v:
                value = dot(v, image_w)
            else:
                value = dot(image_v, w)
            assert dot(mv, w) == value

    print('Dimension-twist reconstruction: ranks 19 and 22. Adding the induction vector gives '
          'ranks 20 and 23, with all 13 twists and all 529 pairings verified modulo 61.')


verify_vacuum_span()
