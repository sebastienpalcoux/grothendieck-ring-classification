"""Different four-supports in a positive quadratic spectrum."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement, product
from math import lcm
from uniform_quadratic import divisors, squarefree_part

if not __debug__:
    raise SystemExit("Run with assertions enabled (no -O).")

def norm(a):
    return sum(x*x for x in a)


@cache
def rows(V, block, src):
    # The first four entries correspond to A, B, P, P'.
    parity = int(V[2] == 2)
    out = []
    for x in product(range(-3,4),repeat=3):
        a = [4 if j == src else 0 for j in range(4)]
        for t,b in zip((1,1)+x,block[2:]):
            a[b] -= t
        if a[2] or a[3]:
            continue
        u = (*a[:2],1,1,*x)
        if norm(u) > 8+2*u[src]:
            continue
        for t,v,b in zip(u,V,block):
            if v == 0 and t or v == 1 and t%2:
                break
            if v <= 2 and t%2 != int(v == 2 and parity):
                break
            if b < 2:
                val = t//2 if v == 1 else t if v == 2 else 0
                if val % 2 != parity:
                    break
        else:
            out.append(u)
    return out


def types():
    # 3 means valuation strictly above 2. Blocks 0 and 1 are
    # distinguished. 2 is a possible further even block.
    for v in (2,3):
        for z in combinations_with_replacement(range(v+1),3):
            V = (2,2,v,v)+z
            for P in combinations_with_replacement(range(3),2):
                for t in product(*[(0,1,2) if j else (3,) for j in z]):
                    block = (0,1)+P+t
                    if any(block.count(j)==2 for j in P if j in (0,1)):
                        continue
                    for j in set(block)-{3}:
                        vz = [a for a,i in zip(V,block) if i == j]
                        top = max(vz)
                        if vz.count(top) == 1 or (top < 3 and vz.count(top)%2):
                            break
                    else:
                        for a,b in product(rows(V,block,0),rows(V,block,1)):
                            if a[1] != b[0] or a[0] < b[1]:
                                continue
                            if any((x-y)%2 for x,y in zip(a,b)):
                                continue
                            if (8+2*a[0]-norm(a))*(8+2*b[1]-norm(b)) < (
                                    2*a[1]-sum(x*y for x,y in zip(a,b)))**2:
                                continue
                            yield V,block,a,b


def packets():
    for V,block,a,b in types():
        tail = tuple(sorted(zip(a[4:],b[4:])))
        if a[0] == 3:
            # Squared norm 14. The -1 entry in the first
            # column is on an axis of valuation two.
            assert norm(a) == 14
            assert V[a.index(-1,4)] == 2
        elif a[1] == -2:
            assert norm(a) == 12
        elif block[2] == block[3]:
            assert norm(a) == 12
            assert all(V[i]==3 for i in range(4,7) if a[i] == -1)
        else:
            # Separated Perron pair, with a single +1,-1
            # tail in each block and a third tail of lower valuation.
            assert block[2:4] == (0,1)
            for i in (0,1):
                j = next(t for t in range(4,7) if (a,b)[i][t] == 1)
                assert block[j] == i and V[j] == 3
        yield a[0],a[1],b[1],tail,int(block[2]==block[3])


def split():
    """L/g is an odd integer <18. Check the norm multiplier m."""
    for g in range(8,137,8):
        for u in range(1,18,2):
            L = g*u
            for h,k in product(divisors(L),repeat=2):
                if h%8 or k < 5 or (k%2 == 0 and k%4):
                    continue
                if k%2 and (g > h or g > 40):
                    continue
                if (g&-g) != (h&-h) or (k&-k) >= (g&-g):
                    continue
                if lcm(g,h,k) != L:
                    continue
                s = Q(1,2)-Q(1,g)-Q(1,h)-Q(1,k)
                assert s >= Q(1,20) and s*L == int(s*L)
                if s*s > Q(1,17)+Q(4,L**2):
                    continue
                x = int(s*L)
                for m in range(1,int((s*(7*g*g+2*g)+2)/x**2)+1,2):
                    T = m*x*x-2
                    if T <= 2 or (T-2)%L:
                        continue
                    c = squarefree_part(T*T-4)
                    if c%8 != 1 or c == 1 or c*s*s*(T-2) > T+2:
                        continue
                    yield g,h,k,L,m,c,T


if __name__ == "__main__":
    data = sorted(set(packets()))
    for v in data:
        print(v)
    # The first displayed configuration allows either placement
    # of the Perron pair. The other five specify the last column.
    expected = [
        (2,-2,2,((0,0),(1,1),(1,1)),i) for i in (0,1)
    ] + [
        (3,-1,1,((-1,1),(0,0),(1,1)),1),
        (3,-1,3,((-1,-1),(0,0),(1,1)),1),
        (2,0,0,((-1,1),(-1,1),(2,0)),1),
        (2,0,0,((-1,1),(0,2),(1,-1)),0),
        (2,0,2,((-1,1),(0,0),(1,-1)),0),
    ]
    assert data == sorted(expected)
    assert not list(split())
    print("No separated pair")

