"""Exact ten-object module and signed path table. Pure Python, no numerical tolerance."""
from functools import cache
from itertools import product
from pathlib import Path
import re

if not __debug__:
    raise SystemExit("Run with assertions enabled (no -O).")

# t = 1/sqrt(phi), t^4=1-t^2.  Products of path amplitudes are in Z[t].
O=(0,0,0,0)
U=(1,0,0,0)
t=(0,1,0,0)
r=(0,0,1,0)

def neg(a):
    return tuple(-x for x in a)

def add(a,b):
    return tuple(x+y for x,y in zip(a,b))

@cache
def mul(a,b):
    w=[0]*7
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            w[i+j]+=x*y
    for k in (6,5,4):
        w[k-4]+=w[k]
        w[k-2]-=w[k]
    return tuple(w[:4])

def dot(v,w):
    x=O
    for a,b in zip(v,w):
        x=add(x,mul(a,b))
    return x

def transpose(A):
    return tuple(zip(*A))

def mm(A,B):
    cols=transpose(B)
    return tuple(tuple(dot(row,col) for col in cols) for row in A)

def identity(n):
    return tuple(tuple(U if i==j else O for j in range(n)) for i in range(n))

def orth(A):
    assert len(A)==len(A[0]) and mm(A,transpose(A))==identity(len(A))

def adjacency(pairs,loops):
    G=[set() for _ in range(10)]
    for i,j in pairs:
        G[i].add(j)
        G[j].add(i)
    for i in loops:
        G[i].add(i)
    return tuple(tuple(sorted(z)) for z in G)

pairs={'a':[(0,2),(1,4),(3,5),(6,9),(8,7)],
       'b':[(0,1),(2,3),(4,5),(6,7),(8,9)],
       'c':[(0,6),(1,4),(2,9),(7,5),(8,3)]}
G={s:adjacency(L,[j for i,j in L]) for s,L in pairs.items()}
G['x']=adjacency([(0,1),(0,8),(1,9),(2,4),(2,7),(3,5),(3,6),(3,7),
                  (4,6),(4,9),(5,7),(5,8),(5,9)],(1,4,5))
F=((r,t),(t,neg(r)))

def checks():
    for key,graph in G.items():
        vertices={0}
        for _ in range(9):
            vertices|={v for u in vertices for v in graph[u]}
        if key=='x':
            assert len(vertices)==10
    for s,L in pairs.items():
        for left in L:
            for right in L:
                block=tuple(tuple(int(j in G['x'][i]) for j in right) for i in left)
                assert block in (((0,0),(0,0)),((1,0),(0,1)),((0,1),(1,1)))
    orth(F)

def sign(s,i,j):
    return -1 if s=='b' and tuple(sorted((i,j))) in ((5,8),(5,9)) else 1

def local(s,i,j,k,l):
    """i-s-j-x-k  to  i-x-l-s-k."""
    assert j in G[s][i] and k in G['x'][j] and l in G['x'][i] and k in G[s][l]
    if sum(k in G['x'][v] for v in G[s][i])==2:
        a=F[int(j==i)][int(l==k)]
    else:
        a=U
    return a if sign(s,j,k)==sign(s,i,l) else neg(a)

@cache
def paths(word,i):
    if not word:
        return ((i,),)
    return tuple((i,)+p for j in G[word[0]][i] for p in paths(word[1:],j))

@cache
def fiber(word,i,j):
    return tuple(p for p in paths(word,i) if p[-1]==j)

def move(word,P,Q):
    """Slide the final x edge of P to the front giving Q."""
    a=U
    for k,s in enumerate(word):
        if Q[k+1] not in G['x'][P[k]] or Q[k+2] not in G['x'][P[k+1]]:
            return O
        a=mul(a,local(s,P[k],P[k+1],Q[k+2],Q[k+1]))
    return a

def braid(word,i,j):
    """Rows and columns are in lexicographic path order with fixed ends."""
    z=(i,j)
    n=len(fiber(word,i,j))
    if word=='ac':
        if z==(4,4):return F
    else:
        a,b=(6,7) if word=='aba' else (2,3)
        if z in ((a,a),(a,9),(9,a),(8,8),(8,9),(9,8)):
            return ((neg(U),),)
        if z==(9,b):return ((t,neg(r)),(neg(r),neg(t)))
        if z==(5,5):return F if word=='aba' else ((t,r),(neg(r),t))
        if z==(b,9):
            return ((neg(r),t),(neg(t),neg(r))) if word=='aba' else ((neg(r),neg(t)),(t,neg(r)))
    assert n<=1
    return identity(n)

def verify_braid(word,other):
    nb=entries=0
    for i,j in product(range(10),repeat=2):
        left=fiber(word,i,j)
        right=fiber(other,i,j)
        assert len(left)==len(right)
        if left:
            T=braid(word,i,j)
            assert len(T)==len(left)
            orth(T)
        P=fiber(word+'x',i,j)
        R=fiber(other+'x',i,j)
        Q=fiber('x'+word,i,j)
        S=fiber('x'+other,i,j)
        assert len(P)==len(Q)==len(R)==len(S)
        if not P:
            continue
        def change(u,v):
            if u[0]!=v[0] or u[-1]!=v[-1]:
                return O
            T=braid(word,u[0],u[-1])
            return T[fiber(word,u[0],u[-1]).index(u)][fiber(other,v[0],v[-1]).index(v)]
        C=tuple(tuple(move(word,u,v) for v in Q) for u in P)
        D=tuple(tuple(move(other,u,v) for v in S) for u in R)
        before=tuple(tuple(change(u[:-1],v[:-1]) for v in R) for u in P)
        after=tuple(tuple(change(u[1:],v[1:]) for v in S) for u in Q)
        for A in (C,D,before,after):orth(A)
        assert mm(C,after)==mm(before,D)
        nb+=1
        entries+=len(P)**2
    print(word,other,nb,'crossing blocks,',entries,'coefficients')
    return entries


def entry(w, w2, p, q):
    """Coefficient of a single move on its local interval."""
    if w[-1] == 'x':
        return local(w[0], p[0], p[1], p[2], q[1])
    if w[0] == 'x' or w in ('bab', 'ca'):
        return entry(w2, w, q, p)
    i, j = p[0], p[-1]
    return braid(w, i, j)[fiber(w, i, j).index(p)][fiber(w2, i, j).index(q)]


def step(w, w2, p, q):
    """Extend the local move by identity on both sides."""
    diff = [i for i, letters in enumerate(zip(w, w2)) if letters[0] != letters[1]]
    a, b = diff[0], diff[-1] + 1
    if p[:a+1] != q[:a+1] or p[b:] != q[b:]:
        return O
    return entry(w[a:b], w2[a:b], p[a:b+1], q[a:b+1])


def signed(s, value):
    return value if s > 0 else neg(value)


def table_data():
    """Read the displayed cycles, the path-order table and the worked example."""
    tex = (Path(__file__).resolve().parents[1]/'hecke_dual.tex').read_text().split(r'\emph{Braid intertwiners.}')[1]
    moves = tex.split(r'\text{position}')[1].split(r'\end{array}')[0]
    cycles = {}
    for row in moves.strip().splitlines()[1:]:
        name, *steps = row.strip().rstrip('\\').lower().split('&')
        cycles[name.strip()] = steps
    assert cycles == dict(ac='acx cax cxa xca xac axc'.split(),
                          aba='abax babx baxb bxab xbab xaba axba abxa'.split())

    table = tex.split(r'\text{product}&ac&aba\\\hline')[1].split(r'\end{array}')[0]
    data = {}
    for row in table.strip().splitlines():
        k, ordering, result, ac, aba = row.strip().rstrip('\\').split('&')
        for w, ends in [('ac', ac), ('aba', aba)]:
            if ends:
                for ij in ends.split(','):
                    assert (w, ij) not in data
                    data[w, ij] = int(k), tuple(map(int, ordering)), result
    example = tex.split(r'\begin{array}{lll}')[1].split(r'\end{array}')[0]
    return cycles, data, re.findall(r'\(([-\d,]+)\)', example)


def display(paths):
    return ','.join(('-' if s < 0 else '') + ''.join(map(str, path[1:-1]))
                    for s, path in paths)


def carry(i, j, w, circle, data):
    ij = str(i) + str(j)
    k, order, result = data.pop((w, ij), (0, (1,), '-'))
    steps = circle[k:] + circle[:k] + [circle[k]]
    ff = fiber(steps[0], i, j)
    assert all(len(fiber(y, i, j)) == len(ff) for y in steps)
    if not ff:
        assert result == '-'
        return 0, []

    assert sorted(order) == list(range(1, len(ff) + 1))
    cur = ini = [(1, ff[a-1]) for a in order]
    history, log = [display(cur)], []
    for z, (y, y2) in enumerate(zip(steps, steps[1:])):
        target = fiber(y2, i, j)
        mat = [[signed(s, step(y, y2, path, q)) for q in target] for s, path in cur]
        ids, active = [], set()
        for a, row in enumerate(mat):
            # The continuing path has coefficient of modulus one or t^2.
            q, = [v for v, x in enumerate(row) if x in (U, neg(U), r, neg(r))]
            if row[q] in (U, neg(U)):
                ids.append((row[q][0], q))
                continue
            b, = [v for v in range(len(mat)) if mat[v][q] in (t, neg(t))]
            ids.append(((1 if a < b else -1) * row[q][2], q))
            if a < b:
                log.append((a+1, b+1))
                active.add((a, b))

        # Check the signed rebasing gives exactly one R on each active pair.
        assert sorted(q for s, q in ids) == list(range(len(target)))
        for u, v in product(range(len(target)), repeat=2):
            s, q = ids[v]
            got = signed(s, mat[u][q])
            want = U if u == v else O
            for a, b in active:
                if (u, v) == (a, a):
                    want = r
                if (u, v) == (b, b):
                    want = neg(r)
                if {u, v} == {a, b}:
                    want = t
            assert got == want, (w, ij, y, u, v, got, want)

        cur = [(s, target[x]) for s, x in ids]
        history.append(display(cur))
        if len(ff) == 1 and z+1 == len(circle)//2:
            minus = w == 'aba' and ij in ('08', '09', '18', '19', '48')
            assert cur[0][0] == (-1 if minus else 1)

    # The recorded sparse product and the final permutation.
    if result == 'P':
        assert len(ini) == 3 and cur == [ini[1], ini[0], ini[2]]
        assert log == [(1, 3), (2, 3)]*2 + [(1, 3)]
    else:
        assert cur == ini
        if result == 'L':
            assert len(ini) == 2 and log == [(1, 2)]*2
        elif result == '-':
            assert len(ini) == 1 and not log
        else:
            assert result in ('HKHK', 'KHKH') and len(log) == 8
            assert len(ini) == 4
            pairs = dict(H=[(1, 3), (2, 4)], K=[(1, 2), (3, 4)])
            for a, c in enumerate(result):
                assert sorted(log[2*a:2*a+2]) == pairs[c]
    return len(ff), history


def symmetries():
    pi = (0, 1, 6, 7, 4, 5, 2, 3, 8, 9)

    def permuted(path):
        return tuple(pi[x] for x in path)

    for i, j in product(range(10), repeat=2):
        for w, b in [('aba', 'bab'), ('ac', 'ca'), ('ax', 'xa'), ('bx', 'xb'), ('cx', 'xc')]:
            assert len(fiber(w, i, j)) == len(fiber(b, i, j))
            for p in fiber(w, i, j):
                for q in fiber(b, i, j):
                    x = entry(w, b, p, q)
                    assert x == entry(b[::-1], w[::-1], q[::-1], p[::-1])
                    if w == 'aba':
                        assert x == entry('bcb', 'cbc', permuted(q), permuted(p))
                    if w[-1] == 'x':
                        s = dict(a='c', b='b', c='a')[w[0]]
                        assert x == entry(s+'x', 'x'+s, permuted(p), permuted(q))


def check_table():
    symmetries()
    cycles, data, example = table_data()
    for w, circle in cycles.items():
        count = entries = 0
        for i in range(10):
            for j in range(i, 10):
                d, history = carry(i, j, w, circle, data)
                if d:
                    weight = 1 if i == j else 2
                    count += weight
                    entries += d*d*weight
                if w == 'aba' and (i, j) == (3, 9):
                    assert history == example
        print(w, count, 'fibers', entries, 'entries')
    assert not data
    print('Signed path table, worked example, reversal and vertex involution passed')

if __name__=='__main__':
    checks()
    assert [verify_braid(*z) for z in [('ac','ca'),('aba','bab'),('bcb','cbc')]]==[124,249,249]
    print('Exact Fibonacci crossings verified.')
    check_table()
