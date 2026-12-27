"""Regenerate graph edges and fusion tensors from four exact connections."""
from argparse import ArgumentParser
from ast import literal_eval
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import json
from pathlib import Path
from subprocess import run, PIPE, DEVNULL
from time import monotonic

HERE = Path(__file__).resolve().parent
def comparison_tables():
    return json.loads((HERE / 'fusion.json').read_text(encoding='utf8'))

# A word is a row of the incidence matrix. A repeated digit is a parallel edge.
# The two rows of graph data use the generators on the right (L0 and L1).
# Factor lists for det(t I - B B^t) have coefficients in descending order.
CASES = {
    'b27': (
        ('B27', 'B27'),
        ('0 2345 23 12 2 5 4 01', '0 2345 23 12 2 4 5 01'),
        [[1,-2], [1,-1], [1,-1], [1,-10,24,-8]],
        '8 cos^2(pi/7)'),
    'q4': (
        ('Q16R', None),
        ('0 01 2 2 34 156 256 3567', '0 4 01 3 47 2 156 567 25 26 36 35'),
        [[1,-3], [1,-3], [1,-2], [1,-1], [1,-8,3]],
        '4 + sqrt(13)'),
    'silverpair': (
        ('S1', 'S5'),
        ('0 5 01 2 12 345 23 24', '0 01 45 35 2 2 12 234'),
        [[1,-1], [1,-1], [1,-4,2], [1,-8,14]],
        '4 + sqrt(2)'),
    'silverfourth': (
        ('S4', 'S4'),
        ('1 023 167 167 567 467 23457 2345677',)*2,
        [[1,-1], [1,-1], [1,-6,1], [1,-22,49]],
        '11 + 6 sqrt(2)'),
}


def require(condition, what):
    if not condition:
        raise ValueError(what)


def matrix(words):
    rows = words.split()
    cols = range(1 + max(int(i) for row in rows for i in row))
    return [[row.count(str(i)) for i in cols] for row in rows]


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def multiply(A, B):
    cols = list(zip(*B))
    return [[sum(a*b for a,b in zip(row,col)) for col in cols] for row in A]


def charpoly(A):
    # Newton identities using exact traces of powers.
    n = len(A)
    P = identity(n)
    traces, coeffs = [0], [1]
    for k in range(1,n+1):
        P = multiply(P,A)
        traces.append(sum(P[i][i] for i in range(n)))
        t = -sum(c * traces[k-i] for i,c in enumerate(coeffs))
        require(t % k == 0, 'nonintegral characteristic coefficient')
        coeffs.append(t//k)
    return coeffs


def expanded(factors):
    result = [1]
    for f in factors:
        v = [0] * (len(result)+len(f)-1)
        for i,x in enumerate(result):
            for j,y in enumerate(f):
                v[i+j] += x*y
        result = v
    return result


def check_even(N, name, B, factors, tables):
    n = len(B)
    I = range(n)
    require(len(N) == n and all(len(row)==n and all(len(v)==n for v in row)
                                for row in N), 'tensor size')
    require(all(type(x) is int and x>=0 for row in N for v in row for x in v),
            'fusion multiplicities')
    unit = identity(n)
    require(N[0] == unit and [v[0] for v in N] == unit, 'two-sided unit')
    star = [next(j for j in I if N[i][j][0]) for i in I]
    require(all(star[star[i]] == i and N[i][j][0] == int(star[i] == j)
                for i,j in product(I, repeat=2)), 'duality')
    require(all(N[i][j][k] == N[star[i]][k][j] == N[k][star[j]][i]
                for i,j,k in product(I, repeat=3)), 'Frobenius reciprocity')
    for i,j in product(I, repeat=2):
        require(multiply(N[j],N[i]) ==
                [[sum(N[i][j][t]*N[t][k][l] for t in I) for l in I] for k in I],
                'associativity')
    mu = max(x for row in N for v in row for x in v)
    if name:
        d = {'dual':star, 'mu':mu, 'N':N}
        require(n==8 and tables.setdefault(name, d)==d, f'{name} mismatch between shadings')
        require(all(N[i][j]==N[j][i] for i,j in product(I,repeat=2)), 'commutativity')
    else:
        require(n==12 and star==[0,1,2,4,3,5,6,7,8,9,11,10], 'Q dual')
    # The root row of B B^t records the object L L*.
    G = multiply(B,list(zip(*B)))
    require(G[0][0]==1 and all(sum(row)>0 for row in zip(*B)), 'root or column')
    require(G == [[sum(G[0][k]*N[i][k][j] for k in I) for j in I] for i in I],
            'canonical object')
    reach = {0}
    for _ in I:
        reach = {j for i in reach for j in I if G[i][j]}
    require(len(reach)==n, 'disconnected graph')
    # The opposite Q graph has two extra nonzero eigenvalues, 2 and 3.
    if n == 12:
        factors = factors + [[1,-2],[1,-3]]
    expected = expanded(factors)
    require(charpoly(G) == expected + [0]*(n+1-len(expected)), 'Gram spectrum')
    return f'{name or "opposite"} rank {n}, mu {mu}, dual {star}'


def check(case, lines):
    tables = {}
    (names, words, factors, index) = CASES[case]
    if case=='silverpair':
        require(lines.pop(0)=='biunitary', 'biunitarity')
    if case=='silverfourth':
        require(lines.pop(0)=='Q ok', 'path operator')
        traces = literal_eval(lines.pop(0).replace(';',','))
        require(lines.pop(0)=='unitary and dual', 'cup or metric')
    require(len(lines)==9 and lines[-1]==case+' complete', 'incomplete GP run')
    size0,N0,size1,N1,B0,B1,P,Q = map(literal_eval, lines[:-1])
    if case=='silverfourth':
        require(traces==[x-y for r,s in zip(N0[2],N0[3]) for x,y in zip(r,s)],
                'traces on paths of length two')
    require([B0,B1]==list(map(matrix,words)), 'edge mismatch')
    odd = identity(len(B0[0]))
    if case == 'silverfourth':
        odd = [odd[j] for j in (0,1,3,2,5,4,6,7)]
    require(P == Q == odd, 'odd duality')
    sides = [check_even(N,label,B,factors,tables) for N,label,B in zip((N0,N1),names,(B0,B1))]
    return tables, [f'{case} | index {index} | odd duality {[r.index(1) for r in P]}', *[f'  {s}, fibres {v}' for s,v in zip(sides,(size0,size1))]]


def replay(case):
    start=monotonic()
    r=run(['gp','-fq','-s','768M', str(HERE/(case+'.gp'))],
          stdin=DEVNULL,stdout=PIPE,stderr=PIPE,text=True,check=True)
    require(not r.stderr,case+' GP diagnostic: '+r.stderr)
    tables,summary=check(case,r.stdout.splitlines())
    return tables, summary, monotonic()-start


def encode(tables):
    # One line for each independently reconstructed tensor.
    return '{\n'+',\n'.join('  '+json.dumps(name)+': '+json.dumps(data,separators=(',',':'))
                           for name,data in tables.items())+'\n}\n'


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('--jobs',type=int,default=1,choices=range(1,5))
    p.add_argument('--emit',action='store_true',
                   help='write the five reconstructed tables to stdout without reading fusion.json')
    p.add_argument('cases',nargs='*',help=' '.join(CASES))
    args=p.parse_args()
    if set(args.cases)-set(CASES):
        p.error('choose from '+', '.join(CASES))
    if args.emit and args.cases:
        p.error('--emit computes all four constructions and accepts no case names')
    calculated={}
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for tables,summary,seconds in pool.map(replay,args.cases or CASES):
            calculated.update(tables)
            if not args.emit:
                print(*summary,f'  PASS ({seconds:.1f}s)',sep='\n',flush=True)
    if args.emit:
        require(len(calculated)==5,'incomplete set of five tensors')
        print(encode(calculated),end='')
    else:
        expected=comparison_tables()
        if not args.cases:
            require(set(expected)==set(calculated),'tensor identifiers')
        for key,table in calculated.items():
            require(expected[key]==table,f'{key} disagrees with fusion.json')
        print('Compared',len(calculated)*512,'fusion coefficients, duals and maxima: PASS')
