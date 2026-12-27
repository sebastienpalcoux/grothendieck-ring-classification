"""Regenerate graph edges and fusion tensors from four connections and three Q-systems."""
from argparse import ArgumentParser
from ast import literal_eval
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import json
from morita import label, incidence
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


EXTENSIONS={
    'q4':('Q10R','Q17N'),
    'silverpair':('S3',),
}
EXTRA_GP={'q4':['bimodules','q10','q17'],'silverpair':['bimodules','s3'],
          'silverfourth':['sign']}
EXPECTED={
    'q4':['Coassociativity on both root lines',
          'Q10R: trace check on 7 and 14 dimensions, ratio 3/2',
          'Q17: fixed 6, system 361 by 22 rank 18, minors 225 by 10 rank 6, four commuting matrices'],
    'silverpair':['Coassociativity on both root lines',
                  'S3: trace check on 8 and 11 dimensions, ratio 1']*2,
    'silverfourth':['S4: pivotal sign -1 at X1 in both shadings']}
# These are checked only after deriving the incidences.  A row is indexed by
# an even simple, the symbols are odd labels, preserving multiplicity.
NEW={
 'Q10R': (
     ('0 1 2 3 3 2 23445 23455 0234 245 1235 345','0 24 0234 245 245 1345 23345 23455'),
     [[1,-1],[1,-3],[1,-3],[1,-24,27]], '12 + 3 sqrt(13)'),
 'Q17N': (
     ('0 1 2 2 3 3 1223345 0223345 2345 2345 2345 2345','0 23 234 235 1234 1235 0223345 22334455'),
     [[1,-2],[1,-2],[1,-2],[1,-38,36]], '19 + 5 sqrt(13)'),
 'S3': (
     ('0 12 34 34 135 245 0145 13445','0 13 24 125 34 345 0145 13445'),
     [[1,-2],[1,-2],[1,-16,14],[1,-4,2]], '8 + 5 sqrt(2)'),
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


def check_even(N, name, B, factors, tables,extra=()):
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
        require(all(N[i][j]==N[j][i] for i,j in product(I,repeat=2))==(name!='Q17N'), 'commutativity type')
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
    factors = factors + list(extra)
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
    require(lines[9:]==EXPECTED.get(case,[]),case+' Q-system and trace output')
    lines=lines[:9]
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
    extra=[[1,-2],[1,-3]] if case=='q4' else []
    sides = [check_even(N0,names[0],B0,factors,tables),
             check_even(N1,names[1],B1,factors,tables,extra)]
    summary=[f'{case} | index {index} | odd duality {[r.index(1) for r in P]}', *[f'  {s}, fibres {v}' for s,v in zip(sides,(size0,size1))]]

    actions={}
    if case=='q4':
        actions['U']=N1
    for key in EXTENSIONS.get(case,()):
        Y,data=label(key,N1)
        actions[key]=data
        words,factors,index=NEW[key]
        B,D=data['B'],data['D']
        require((incidence(B),incidence(D))==words,key+' graph pair')
        require(min(sum(N1[data["z"]][data["z"]][k]*N1[k][data["z"]][i]
                        for k in range(len(N1)))+N1[data["z"]][data["z"]][i]
                    for i in range(len(N1)))>0,key+' generation')
        require(N1[data["z"]][data["z"]][data["z"]]==(10 if key=='Q17N' else 3),
                'third box dimension')
        check_even(N1,names[1],list(map(list,B)),factors,tables,[[1,-3]] if key=='Q10R' else [])
        y=check_even(Y,key,list(map(list,D)),factors,tables)
        summary.extend([f'{key} | index {index} | odd ranks {data["odd_ranks"]}',
                        '  '+str(data['counts']),'  '+y,
                        '  B: '+words[0],'  D: '+words[1],
                        '  input indicators '+str(data['input_signs']),
                        '  output indicators '+str(data['output_signs'])])
    if case=='silverfourth':
        summary.extend(EXPECTED[case])
    return tables, json.loads(json.dumps(actions)), summary


def replay(case):
    start=monotonic()
    r=run(['gp','-fq','-s','768M', *[str(HERE/(tag+'.gp')) for tag in [case]+EXTRA_GP.get(case,[])]],
          stdin=DEVNULL,stdout=PIPE,stderr=PIPE,text=True,check=True)
    require(not r.stderr,case+' GP diagnostic: '+r.stderr)
    tables,actions,summary=check(case,r.stdout.splitlines())
    return tables, actions, summary, monotonic()-start


def encode(tables):
    # One line for each independently reconstructed tensor.
    return '{\n'+',\n'.join('  '+json.dumps(name)+': '+json.dumps(data,separators=(',',':'))
                           for name,data in tables.items())+'\n}\n'


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('--jobs',type=int,default=1,choices=range(1,5))
    g=p.add_mutually_exclusive_group()
    g.add_argument('--actions',action='store_true',help='emit underlying tables and both actions')
    g.add_argument('--emit',action='store_true',
                   help='write the eight reconstructed tables to stdout without reading fusion.json')
    p.add_argument('cases',nargs='*',help=' '.join(CASES))
    args=p.parse_args()
    if set(args.cases)-set(CASES):
        p.error('choose from '+', '.join(CASES))
    if (args.emit or args.actions) and args.cases:
        p.error('the export option computes all four constructions and accepts no case names')
    calculated={}
    intermediate={}
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for tables,actions,summary,seconds in pool.map(replay,args.cases or CASES):
            calculated.update(tables)
            intermediate.update(actions)
            if not (args.emit or args.actions):
                print(*summary,f'  PASS ({seconds:.1f}s)',sep='\n',flush=True)
    if args.actions:
        print(encode(intermediate),end='')
    elif args.emit:
        require(len(calculated)==8,'incomplete set of eight tensors')
        print(encode(calculated),end='')
    else:
        expected=comparison_tables()
        recorded=json.loads((HERE/'actions.json').read_text())
        for key,data in intermediate.items():
            require(data==recorded[key],key+' action or intermediate data')
        if not args.cases:
            require(set(recorded)==set(intermediate),'intermediate identifiers')
        if not args.cases:
            require(set(expected)==set(calculated),'tensor identifiers')
        for key,table in calculated.items():
            require(expected[key]==table,f'{key} disagrees with fusion.json')
        print('Compared',len(calculated)*512,'fusion coefficients, duals and maxima: PASS')
