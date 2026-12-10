"""Exact conductor-5 branch and gauge-scaled connection on 57 faces.
All arithmetic uses Q(phi,i), with phi^2=1+phi. No numerical solver.
Run with an optional output filename to export direct and inverse cells.
"""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
import json,sys

def kmul(u,v):
    a,b=u;c,d=v
    return (a*c+b*d,a*d+b*c+b*d)
def kinv(u):
    a,b=u;n=a*a+a*b-b*b
    return ((a+b)/n,-b/n)

class K(tuple):
    def __new__(cls,a=0,b=0,c=0,d=0):
        if isinstance(a,K):return a
        return tuple.__new__(cls,tuple(map(F,(a,b,c,d))))
    def __add__(x,y):return K(*(a+b for a,b in zip(x,K(y))))
    __radd__=__add__
    def __neg__(x):return K(*(-a for a in x))
    def __sub__(x,y):return x+-K(y)
    def __rsub__(x,y):return K(y)+-x
    def __mul__(x,y):
        y=K(y)
        a=kmul(x[:2],y[:2]);b=kmul(x[2:],y[2:])
        c=kmul(x[:2],y[2:]);d=kmul(x[2:],y[:2])
        return K(a[0]-b[0],a[1]-b[1],c[0]+d[0],c[1]+d[1])
    __rmul__=__mul__
    def conj(x):return K(x[0],x[1],-x[2],-x[3])
    def inverse(x):
        z=x*x.conj();a,b=kinv(z[:2]);return x.conj()*K(a,b)
    def __truediv__(x,y):return x*K(y).inverse()
    def __rtruediv__(x,y):return K(y)*x.inverse()
    def __pow__(x,e):
        if e<0:return x.inverse()**(-e)
        z=K(1)
        while e:
            if e%2:z=z*x
            x=x*x;e//=2
        return z

Z0=K();ONE=K(1);phi=K(0,1)
P=((0,),(1,2,4,5,6),(0,1),(2,),(4,5),(4,),(2,3))
Q=((0,),(0,1),(1,2,4,5,6),(2,4),(4,),(3,5),(5,))
star=(0,1,2,3,4,6,5);ds=(0,1,2,3,5,4,6)
d=(ONE,8+12*phi,1+3*phi,1+3*phi,3+6*phi,2+3*phi,2+3*phi)
D=tuple(d[j] for j in (0,2,1,4,5,6,3))

delta = 1 + phi
z = [sum((d[i] for i in range(7) if j in P[i]), Z0) / delta for j in range(7)]
for incidence, weights in ((P, d), (Q, D)):
    assert [sum((z[j] for j in row), Z0) for row in incidence] == [delta*w for w in weights]
    assert [sum((weights[i] for i,row in enumerate(incidence) if j in row), Z0)
            for j in range(7)] == [delta*w for w in z]
S=[(x,m,y,n) for x,m,y,n in product(range(7),repeat=4)
   if m in P[x] and m in Q[y] and n in P[star[x]] and n in Q[ds[y]]]
assert len(S)==57

def norm_system():
    groups=defaultdict(list)
    for j,(x,m,y,n) in enumerate(S):
        for t in ((x,m,y,None),(x,None,y,n),(x,m,None,n),(None,m,y,n)):
            groups[t].append(j)
    sums = [(faces, d[x]*D[y] if x is not None and y is not None else z[m]*z[n])
            for (x,m,y,n), faces in groups.items()]
    known = {}
    while len(known) < len(S):
        for faces, total in sums:
            missing = [j for j in faces if j not in known]
            if len(missing) == 1:
                j, = missing
                known[j] = total - sum((known[k] for k in faces if k != j), Z0)
                break
        else:
            raise AssertionError('The row and column sums did not determine every face.')
    assert all(sum((known[j] for j in faces), Z0) == total for faces,total in sums)
    values = [known[j] for j in range(len(S))]
    for h in values:
        assert h[2:]==(0,0)
        # exact positivity of a+b phi = (2a+b+b sqrt(5))/2
        a,b=2*h[0]+h[1],h[1]
        assert ((a>=0 and (b>=0 or a*a>5*b*b)) or (b>0 and 5*b*b>a*a))
        assert h!=Z0
    return values

def branch():
    r = 1 / phi
    sqrt5 = 2*phi - 1
    c = r**3 / (3*sqrt5)
    i = K(0, 0, 1)
    A = c*(1 + 2*i*r**2)
    B = -c*(r**3 + 2*i*r)
    C = -sqrt5*c
    H = c*(2+i)
    J = r**6
    return [
        [ONE, ONE, ONE, ONE, ONE],
        [ONE, A, B, C, H],
        [ONE, B, J, B.conj(), C],
        [ONE, C, B.conj(), A.conj(), H.conj()],
        [ONE, H, C, H.conj(), C],
    ]


def matmul(A,B):
    return [[sum((x*y for x,y in zip(row,col)),Z0) for col in zip(*B)] for row in A]

def ident(n):
    return [[ONE if i==j else Z0 for j in range(n)] for i in range(n)]

def solve_face_ratios(equations, known):
    """Fill a,b,c,d from ab/(cd)=r when three entries are known."""
    keys = {key for face, _ in equations for key in face}
    while not keys.issubset(known):
        for face, target in equations:
            missing = [key for key in face if key not in known]
            if len(missing) != 1:
                continue
            key, = missing
            plus = minus = ONE
            for position, edge in enumerate(face):
                if edge == key:
                    continue
                if position < 2:
                    plus *= known[edge]
                else:
                    minus *= known[edge]
            ratio = target * minus / plus
            known[key] = ratio if key in face[:2] else ratio.inverse()
            break
        else:
            raise AssertionError('The face ratios did not determine every entry.')
    for (a,b,c,e), target in equations:
        assert known[a] * known[b] == target * known[c] * known[e]


def check_edge_gauge(amplitudes, weights):
    """Fix a spanning tree, then construct all squared edge scales."""
    equations = []
    neighbors = defaultdict(list)
    for (x,m,y,n), amp, weight in zip(S, amplitudes, weights):
        face = ((0,x,m), (1,m,y), (2,y,n), (3,n,x))
        equations.append((face, amp * amp.conj() * d[x] * D[y] / weight))
    edges = {edge for face, _ in equations for edge in face}
    for edge in edges:
        part, i, j = edge
        u, v = (part,i), ((part+1)%4,j)
        neighbors[u].append((v,edge))
        neighbors[v].append((u,edge))
    # Tree rooted at x_0, with corners x,m,y,n numbered 0,1,2,3.
    order = [(0,0)]
    seen = set(order)
    scales = {}
    for u in order:
        for v,edge in sorted(neighbors[u]):
            if v not in seen:
                order.append(v)
                seen.add(v)
                scales[edge] = ONE
    assert len(seen) == 28 and len(scales) == 27 and len(edges) == 56
    solve_face_ratios(equations, scales)


def make_cells():
    h=norm_system();U=branch()
    hub=[k for k,(x,m,y,n) in enumerate(S) if (x,y)==(1,2)]
    assert len(hub)==25
    prob=[x/(d[1]*D[2]) for x in (h[k] for k in hub)]
    r = 1 / phi
    squared_row = prob[:5]
    assert [16*v for v in squared_row] == [r**8, 3*(3-phi), 3*phi, 3*(3-phi), 12*r**3]
    assert list(prob[::5]) == squared_row
    for j,k in product(range(5), repeat=2):
        inner = sum((u*weight*v.conj() for u,weight,v in zip(U[j], squared_row, U[k])), Z0)
        assert inner == (squared_row[0]/squared_row[j] if j == k else Z0)
    a = r**4/4  # positive square root of the first squared modulus
    assert a*a==prob[0]
    for i,j in product(range(5),repeat=2):
        assert U[i][j]*U[i][j].conj()==prob[5*i+j]*prob[0]/(prob[5*i]*prob[j])
    # Physical branch is similar to M=W diag(prob[0,j]/a).
    M=[[u*prob[j]/a for j,u in enumerate(row)] for row in U]
    B=matmul(M,M);power=ident(5)
    for j in range(5):power=matmul(power,B)
    assert power==ident(5) and sum((B[j][j] for j in range(5)),Z0)==2+phi
    horizontal=defaultdict(dict);vertical=defaultdict(dict)
    for k,(x,m,y,n) in enumerate(S):
        horizontal[x,y][m,n]=k;vertical[m,n][x,y]=k
    completion = (
        ('even', (2,1), (2,0,1,0)), ('even', (4,2), (4,4,2,4)),
        ('odd', (0,0), (0,0,0,0)), ('odd', (1,1), (1,1,1,1)),
        ('odd', (2,4), (1,2,3,4)), ('odd', (4,2), (1,4,3,2)),
        ('odd', (4,4), (1,4,3,4)), ('even', (1,3), (1,2,3,2)),
        ('odd', (2,2), (3,2,2,2)), ('odd', (4,5), (1,4,4,5)),
        ('odd', (5,4), (1,5,5,4)), ('odd', (5,5), (1,5,6,5)),
    )
    exceptional = {face for _,_,face in completion}
    known = {j:ONE for j,face in enumerate(S) if face not in exceptional}
    assert len(known) == 45
    for pos,j in enumerate(hub):
        known[j] = U[pos//5][pos%5]
    block_counts = [len(block) for part in (horizontal,vertical) for block in part.values()]
    assert sorted(block_counts) == [1]*41 + [4]*12 + [25]
    for parity, ends, new_face in completion:
        blocks = horizontal if parity == 'even' else vertical
        block = blocks[ends]
        a,b,c,e = [block[k] for k in sorted(block)]
        assert [S[j] for j in (a,b,c,e) if j not in known] == [new_face]
        assert h[a] == h[e] and h[b] == h[c]
        solve_face_ratios([((a,e,b,c), -h[a]/h[b])], known)
    assert known[S.index((2,0,1,0))] == -r**5/3
    amp = [known[j] for j in range(len(S))]
    check_edge_gauge(amp, h)
    cells={}
    for k,(x,m,y,n) in enumerate(S):
        L=d[x]*D[y];R=z[m]*z[n];A=amp[k];V=h[k]/(L*A)
        x,m,y,n=x,m+14,y+7,n+21
        for key,direct,reverse in (((x,m,y,n),A,h[k]/(L*A)),((y,n,x,m),A*L/R,h[k]*R/(L*L*A)),
                                   ((m,x,n,y),V,h[k]/(R*V)),((n,y,m,x),V,h[k]/(R*V))):
            assert key not in cells
            cells[key]=direct,reverse
    blocks=defaultdict(dict)
    for (a,b,c,d0),v in cells.items():blocks[a,c][b,d0]=v
    for blk in blocks.values():
        ms=sorted(set(k[0] for k in blk));ns=sorted(set(k[1] for k in blk))
        assert len(ms)==len(ns) and len(blk)==len(ms)**2
        M=[[blk[m,n][0] for n in ns] for m in ms]
        N=[[blk[m,n][1] for m in ms] for n in ns]
        assert matmul(M,N)==ident(len(ms)) and matmul(N,M)==ident(len(ms))
    return cells

def check_branch_inclusions(cells):
    """Compute both inclusions on new depth-six blocks in both shadings."""
    horizontal = defaultdict(set)
    for start, step, end, vertical_step in cells:
        horizontal[start].add(step)

    def paths(root, length):
        paths_at_depth = [(root,)]
        for _ in range(length):
            paths_at_depth = [path + (neighbor,) for path in paths_at_depth
                              for neighbor in sorted(horizontal[path[-1]])]
        return paths_at_depth

    def new_paths(root, length):
        old = {path[-1] for path in paths(root, length - 2)}
        return [path for path in paths(root, length) if path[-1] not in old]

    for positive, opposite in ((0, 7), (7, 0)):
        targets = new_paths(positive, 6)
        dual_branch = new_paths(opposite, 5)
        assert len(targets) == 5
        assert len({path[-1] for path in dual_branch}) == len(dual_branch) == 4
        same_end = [(i,j) for i,left in enumerate(targets)
                    for j,right in enumerate(targets) if left[-1] == right[-1]]
        assert len(same_end) == 7
        projections = []
        for branch in new_paths(positive, 5):
            projections.append([[ONE if i == j and path[-2] == branch[-1] else Z0
                                 for j in range(5)] for i,path in enumerate(targets)])
        for branch in dual_branch:
            strips = []
            for path in targets:
                direct, inverse = ONE, ONE
                for a, h, v, t in zip(branch, branch[1:], path[1:], path[2:]):
                    factor, reverse = cells.get((a,h,t,v),(Z0,Z0))
                    direct *= factor
                    inverse *= reverse
                strips.append((direct,inverse))
            projected = [[inv*amplitude if targets[i][-1] == targets[j][-1] else Z0
                          for j,(amplitude,_) in enumerate(strips)]
                         for i,(_,inv) in enumerate(strips)]
            assert matmul(projected,projected) == projected
            projections.append(projected)

        # Prefix and suffix inclusions each partition the new depth-six paths.
        # At these endpoints only depth-five branch paths can contribute.
        for family in (projections[:4], projections[4:]):
            assert all(sum((p[i][j] for p in family), Z0) == (ONE if i == j else Z0)
                       for i,j in product(range(5), repeat=2))
            zero = [[Z0]*5 for _ in range(5)]
            for a,p in enumerate(family):
                for b,q in enumerate(family):
                    assert matmul(p,q) == (p if a == b else zero)

        # Close the linear span of the identity under left multiplication by
        # each compressed generator. Matrices have only seven allowed entries.
        pivots = {}
        frontier = [ident(5)]
        while frontier and len(pivots) < len(same_end):
            matrix = frontier.pop()
            vector = [matrix[i][j] for i,j in same_end]
            for at, row in sorted(pivots.items()):
                multiple = vector[at]
                if multiple != Z0:
                    vector = [x - multiple*y for x,y in zip(vector,row)]
            pivot = next((j for j,x in enumerate(vector) if x != Z0), None)
            if pivot is not None:
                pivots[pivot] = [x/vector[pivot] for x in vector]
                frontier.extend(matmul(generator,matrix) for generator in projections)
        assert len(pivots) == len(same_end), (positive, len(pivots))


if __name__=='__main__':
    cells=make_cells()
    check_branch_inclusions(cells)
    if len(sys.argv)>1:
        with open(sys.argv[1],'w') as f:
            json.dump({'basis':['1','phi','i','phi*i'],'cells':[
              [*k,[str(x) for x in a],[str(x) for x in b]] for k,(a,b) in sorted(cells.items())]},f,separators=(',',':'))
    print('57 faces, 228 oriented scalars and inverse crossings checked over Q(phi,i).')
