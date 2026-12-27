"""Construct the 17 integral models and put them in catalogue order.
The permutations only give names to simple objects. No external character tables are used.
"""
from itertools import permutations, product
from math import isqrt

if not __debug__:
    raise SystemExit("Run with assertions enabled (no -O).")

def cyclic_extension(m, n, a):
    """C_m semidirect C_n, generator acting by a."""
    assert pow(a, n, m) == 1 and all(pow(a, j, m) != 1 for j in range(1, n))
    return list(product(range(m), range(n))), lambda g,h: (
        (g[0]+pow(a,g[1],m)*h[0]) % m, (g[1]+h[1]) % n)


def permutation_group(n, even):
    def odd(g):
        return sum(i > j for b, j in enumerate(g) for i in g[:b]) % 2
    elements = [g for g in permutations(range(n)) if not even or not odd(g)]
    return elements, lambda g,h: tuple(g[i] for i in h)


def binary():
    unit = (1, 0, 0, 1)
    elements = [x for x in product(range(3), repeat=4) if
                (x[0]*x[3]-x[1]*x[2])%3 == 1]
    elements.insert(0, elements.pop(elements.index(unit)))
    def mul(g,h):
        a,b,c,d = g
        w,x,y,z = h
        return ((a*w+b*y)%3, (a*x+b*z)%3, (c*w+d*y)%3, (c*x+d*z)%3)
    return elements, mul


def kac(elements, mul):
    """Kac algebra for the noncommutative ring at 24 in the group basis.
    In the lists of terms below the coproduct and antipode are doubled.
    """
    one = elements[0]
    def neg(g):
        return tuple(-x%3 for x in g)
    def inv(g):
        a,b,c,d = g
        return d,-b%3,-c%3,a
    def sigma(g):
        a,b,c,d = g
        return a,-b%3,-c%3,d
    def delta(g):
        return [(1,g,g),(1,neg(g),g),(1,g,sigma(g)),(-1,neg(g),sigma(g))]
    def antipode(g):
        h = inv(g)
        return [(1,h),(1,neg(h)),(1,sigma(h)),(-1,neg(sigma(h)))]
    def terms(seq):
        sums = {}
        for coeff,*key in seq:
            key = tuple(key)
            sums[key] = sums.get(key,0)+coeff
        return {k:v for k,v in sums.items() if v}
    assert terms(delta(one)) == {(one,one):2}
    for g in elements:
        D = delta(g)
        assert terms((a,x) for a,x,y in D) == terms((a,y) for a,x,y in D) == {(g,):2}
        assert terms((a,inv(x),inv(y)) for a,x,y in D) == terms(delta(inv(g)))
        assert terms((a*b,x,y,z) for a,t,z in D for b,x,y in delta(t)) == terms(
                     (a*b,x,y,z) for a,x,t in D for b,y,z in delta(t))
        assert terms((a*b,mul(s,y)) for a,x,y in D for b,s in antipode(x)) == {(one,):4}
        assert terms((a*b,mul(x,s)) for a,x,y in D for b,s in antipode(y)) == {(one,):4}
        assert terms((a*b,y) for a,x in antipode(g) for b,y in antipode(x)) == {(g,):4}
        for h in elements:
            assert terms((a*b,mul(x,z),mul(y,t)) for a,x,y in D for b,z,t in delta(h)) == terms(
                         (2*a,x,y) for a,x,y in delta(mul(g,h)))


def class_sums(elements, mul):
    """Class algebra in the basis of class sums, with the unit first."""
    index = {g:i for i,g in enumerate(elements)}
    n = len(elements)
    prod = [[index[mul(x,y)] for y in elements] for x in elements]
    inv = [row.index(0) for row in prod]
    classes, num = [], {}
    for i in range(n):
        if i not in num:
            C = sorted({prod[prod[j][i]][inv[j]] for j in range(n)})
            num.update(dict.fromkeys(C,len(classes)))
            classes.append(C)
    size = list(map(len, classes))
    assert size[0] == 1 and len(size) == 7 and sum(size) == n
    star = [num[inv[C[0]]] for C in classes]
    lookup = {x:num[i] for i,x in enumerate(elements)}
    structure = []
    for C in classes:
        M = []
        for D in classes:
            coeff = [0]*7
            for x,y in product(C,D):
                coeff[num[prod[x][y]]] += 1
            assert all(a % b == 0 for a,b in zip(coeff,size))
            M.append([a//b for a,b in zip(coeff,size)])
        structure.append(M)
    return structure, size, star, lookup, [elements[C[0]] for C in classes]


I = range(7)


def times(x, M, p):
    return [sum(a*b for a,b in zip(x,col)) % p for col in zip(*M)]


def invert(M, p):
    A = [row+[int(i==j) for j in I] for i,row in enumerate(M)]
    for i in I:
        j = next((j for j in range(i,7) if A[j][i]), None)
        if j is None:
            return None
        A[i], A[j] = A[j], A[i]
        c = pow(A[i][i],-1,p)
        A[i] = [c*x%p for x in A[i]]
        for j in I:
            if i != j:
                A[j] = [(x-A[j][i]*y)%p for x,y in zip(A[j],A[i])]
    return [row[7:] for row in A]


def rep(group, twist=False):
    structure, size, star, lookup, reps = class_sums(*group)
    n = sum(size)
    # The prime field contains all n-th roots. We evaluate the
    # ordinary characters by reduction at this split prime.
    p = n+1
    while any(p % d == 0 for d in range(2,isqrt(p)+1)):
        p += n
    # Pick a central generator and express each class sum as a polynomial in it.
    for a in range(2,p):
        M = [[sum(pow(a,i,p)*structure[i][j][k] for i in I)%p
              for k in I] for j in I]
        powers = [[1,0,0,0,0,0,0]]
        for _ in I:
            powers.append(times(powers[-1], M, p))
        inverse = invert(powers[:7], p)
        if inverse:
            break
    assert inverse
    relation = times(powers[7], inverse, p)
    roots = [x for x in range(p) if
             (pow(x,7,p)-sum(b*pow(x,j,p) for j,b in enumerate(relation))) % p == 0]
    assert len(roots) == 7
    rows = []
    for x in roots:
        eigen = times([pow(x,j,p) for j in I],zip(*inverse),p)
        # eigen[i] = size[i] * chi[i]/chi[0].
        norm = sum(eigen[i]*eigen[star[i]]*pow(size[i],-1,p) for i in I)
        d2 = n*pow(norm,-1,p) % p
        d = isqrt(d2)
        assert d > 0 and d*d == d2
        rows.append([w*d*pow(c,-1,p)%p for w,c in zip(eigen,size)])
    rows.sort(key=lambda x:(x != [1]*7,x[0],x))
    assert rows[0] == [1]*7 and sum(x[0]**2 for x in rows) == n

    def acting(x,y):
        if twist and x[lookup[2,0,0,2]] != x[0]:
            # The diagonal involution acts on the right-hand character.
            return [y[lookup[a, -b%3, -c%3, d]] for a,b,c,d in reps]
        return y

    def mult(x,y):
        xy = [a*b*c for a,b,c in zip(x,acting(x,y),size)]
        return [sum(xy[i]*z[star[i]] for i in I)*pow(n,-1,p)%p for z in rows]
    return [[mult(x,y) for y in rows] for x in rows]


def tensor(rule):
    return [[[terms.count(k) for k in I] for terms in
             [rule(i,j) for j in I]] for i in I]


def sixteen(a):
    # A fixed degree lifts twice. The nontrivial twist gives a cyclic line group.
    free = sorted({tuple(sorted((i,a*i % 8))) for i in range(1,8) if i != 4})
    assert len(free) == 3
    def mul(i,j):
        if j < i:
            return mul(j,i)
        if j < 4:
            return [(i+j)%4]  # lines labelled by powers of a lift of degree 4
        if i < 4:
            r = (free[j-4][0]+4*i)%8
            return [4+next(k for k,C in enumerate(free) if r in C)]
        degrees = [(x+y)%8 for x in free[i-4] for y in free[j-4]]
        terms = []
        for r in (0,4):
            # The two summands in a fixed degree are exchanged.
            assert degrees.count(r) % 2 == 0
            terms += [r//4,2+r//4]*(degrees.count(r)//2)
        for k,C in enumerate(free):
            assert degrees.count(C[0]) == degrees.count(C[1])
            terms += [4+k]*degrees.count(C[0])
        return terms
    return tensor(mul)


def quaternion(e):
    # Central grades (a,pi), irreducible S3 labels pi=0,1,2, then one free orbit.
    def mul(i,j):
        if j < i:
            return mul(j,i)
        if j == 6:
            if i == 6:
                # Reciprocal multiplicities on the central grades, then dimension.
                return [0,1,2,2,3,4,5,5]+[6]*((6**2-12)//6)
            return [6]*(1+int(i%3==2))
        a,x = divmod(i,3)
        b,y = divmod(j,3)
        if x == y == 2:
            terms = [0,1,2]
        elif 2 in (x,y):
            terms = [2]
        else:
            terms = [(x+y+e*a*b)%2]
        return [3*(a^b)+l for l in terms]
    return tensor(mul)


def bundles():
    # A5-equivariant matrices on five points. Three lines, the three-dimensional
    # representation of A4, three simple bundles off the diagonal.
    def mul(i,j):
        if i < 3 and j < 3:
            return [(i+j)%3]
        if i == 3 or j == 3:
            if i == j:
                return [0,1,2,3,3]
            return [3] if min(i,j) < 3 else [4,5,6]
        if i < 3:
            return [4+(j-4+i)%3]
        if j < 3:
            return [4+(i-4-j)%3]
        return [(i-j)%3,3,4,5,6]
    return tensor(mul)


def models():
    for i, G in ((1,(7,1,1)),(3,(8,2,7)),(5,(8,2,3)),(10,(11,2,10)),
                 (13,(13,3,3)),(21,(7,6,3)),(27,(13,4,5)),(30,(11,5,3))):
        yield i, rep(cyclic_extension(*G))
    H = binary()
    kac(*H)
    yield 11, rep(H, True)
    yield 12, rep(H)
    yield 49, rep(permutation_group(5,False))
    yield 93, rep(permutation_group(6,True))
    yield 7, sixteen(-1)
    yield 9, sixteen(3)
    yield 22, quaternion(0)
    yield 24, quaternion(1)
    yield 31, bundles()


# The i-th entry gives the model index of catalogue label i.
# Keys are the numeric parts of the identifiers, not row numbers.
LABELS = {
     1: '0125436',  3: '0132546',  5: '0132456',  7: '0213456',
     9: '0213546', 10: '0123546', 11: '0123546', 12: '0123546',
    13: '0123465', 21: '0512436', 22: '0341526', 24: '0134526',
    27: '0312456', 30: '0142356', 31: '0123465', 49: '0132546',
    93: '0123456',
}


def relabel(M,p):
    assert p[0] == 0 and sorted(p) == list(I)
    return [[[M[i][j][k] for k in p] for j in p] for i in p]


def labelled():
    out = {i:relabel(M,tuple(map(int,LABELS[i]))) for i,M in models()}
    assert set(out) == set(LABELS) and len(out) == 17
    return out


def braided_fibers():
    """Semion pullback, then the metric C8 action and tensorator (exponents of exp(pi*i/8))."""
    for a,b,c in product(range(4), repeat=3):
        def j(x,y):
            return x*(y//2)
        assert (j(a,b)+j((a+b)%4,c)+a*b*c-j(b,c)-j(a,(b+c)%4))%2==0

    def o(x,y,z):
        return 8*x*((y+z)//8)
    def t(x,y):
        return 8*x*bool(y)
    def lam(x,y):
        return -(x%2)*((-y)%8)
    def act(x,y):
        return (-y if x%2 else y)%8

    for a,b,c in product(range(8),repeat=3):
        i,j,k = (-a)%8,(-b)%8,(-c)%8
        ab,bc = (a+b)%8,(b+c)%8
        for d in range(8):
            assert (o(a,b,c)+o(a,bc,d)+o(b,c,d)-o(ab,c,d)-o(a,b,(c+d)%8))%16==0
        assert (a*bc-a*b-a*c+o(a,b,c)-o(b,a,c)+o(b,c,a))%16==0
        assert (ab*c-a*c-b*c-o(a,b,c)+o(a,c,b)-o(c,a,b))%16==0
        assert (o(a,b,c)+t(a,b)+t(ab,c)-o(i,j,k)-t(b,c)-t(a,bc))%16==0
        assert (t(a,b)+a*b-i*j-t(b,a))%16==0
        assert (t(a,b)+t(i,j))%16==0
        # The first associativity route applies J to X,Y, then to XY,Z.
        y,z = act(a,b),act(a+b,c)
        xy,yz = (a+y)%8,(b+act(b,c))%8
        left = lam(a,b)+lam(xy,c)+o(a,y,z)
        right = lam(b,c)+lam(a,yz)+(a%2)*t(b,act(b,c))
        assert (left-right)%16==0
        assert (a+y+z)%8==(a+act(a,yz))%8
    print("Fiber functors on braided models: 64 and 512 triples, metric pentagon on 4096 quadruples.")



if __name__ == "__main__":
    from json import loads
    from pathlib import Path
    braided_fibers()
    catalogue = loads((Path(__file__).resolve().parents[1]/'realized_rings.json').read_text())
    tensors = {int(r["id"][1:]):r["N"] for r in catalogue["rings"] if r["id"].startswith("I")}
    assert labelled() == tensors
    print("All 17 integral models agree with the catalogue on all 343 coefficients per ring.")
