"""Rank-five catalogue and optional exact checks. Requires Python 3.9+.

Run python3 verify.py to check rings.json without writing anything.
Use --row 14, --moment 3539 or --pair 5 931 for the ten nonunit products.
Use --compare PATH with a separate bounded_witnesses.json to check all
17 explicit identifications. The classification proof is independent of
this file. No third-party modules or network access are needed.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations_with_replacement, permutations, product
import json
from pathlib import Path

LETTERS = '1ABXY'
I = range(5)
PAIRS = list(combinations_with_replacement(range(1, 5), 2))
RELABELINGS = [(0,) + p for p in permutations(range(1, 5))]
DATA = Path(__file__).resolve().with_name('rings.json')


def require(statement, detail):
    if not statement:
        raise ValueError(detail)


def tensor(rule):
    return [[rule(i, j) for j in I] for i in I]


def unit(k):
    return [int(k == r) for r in I]


def products(*words):
    """AA, AB, AX, AY, BB, BX, BY, XX, XY, YY. Repetition is addition."""
    require(len(words) == 10, words)
    table = {}
    for pair, word in zip(PAIRS, words):
        require(set(word) <= set(LETTERS), word)
        table[pair] = [word.count(c) for c in LETTERS]
    return tensor(lambda i, j: unit(i+j) if i*j == 0 else table[min(i,j), max(i,j)])


def near(cyclic, m):
    def rule(i, j):
        if i == j == 4:
            return [1, 1, 1, 1, m]
        if max(i, j) == 4:
            return unit(4)
        return unit((i+j) % 4 if cyclic else i ^ j)
    return tensor(rule)


def su2(level, labels, twist=False):
    def rule(i, j):
        a, b = labels[i], labels[j]
        shift = twist and a % 2 == b % 2 == 1
        support = range(abs(a-b), min(a+b, 2*level-a-b)+1, 2)
        return [int((level-k if shift else k) in support) for k in labels]
    return tensor(rule)


def models():
    """One model per row of Table 1, with labels in order A,B,X,Y."""
    c4 = ['g', 'g^2', 'g^3', 'rho']
    v4 = ['a', 'b', 'ab', 'rho']
    syms = ['g', 'Z', 'X', 'Y']
    return [
        ('Vec(C5)', r'\Vec_{C_5}', ['g','g^2','g^3','g^4'],
         tensor(lambda i, j: unit((i+j) % 5))),
        ('TY(C4)', r'\mathrm{TY}(C_4)', c4, near(True, 0)),
        ('TY(C2 x C2)', r'\mathrm{TY}(C_2^2)', v4, near(False, 0)),
        ('Rep(AGL(1,5))', r'\Rep(\mathrm{AGL}(1,5))', c4, near(True, 3)),
        ('C4+4', r'C_4+4', c4, near(True, 4)),
        ('C2 x C2+4', r'C_2^2+4', v4, near(False, 4)),
        ('Rep(C7 semidirect C3)', r'\Rep(C_7\rtimes C_3)', ['alpha','alpha^2','X','Y'],
         products('B','1','X','Y','A','X','Y','XYY','1ABXY','XXY')),
        ('SU(2)_4', r'\mathrm{SU}(2)_4', ['4','2','1','3'], su2(4,[0,4,2,1,3])),
        ('LPR 7', r'\mathrm{LPR}\ 7', syms, su2(4,[0,4,2,1,3],True)),
        ('Rep(D14)', r'\Rep(D_{14})', ['sign','V1','V2','V3'],
         products('1','B','X','Y','1AX','BY','XY','1AY','BX','1AB')),
        ('Rep(S4)', r'\Rep(S_4)', ['sign','Z','standard','sign x standard'],
         products('1','B','Y','X','1AB','XY','XY','1BXY','ABXY','1BXY')),
        ('LPR 11', r'\mathrm{LPR}\ 11', syms,
         products('1','B','Y','X','1AB','XY','XY','ABXY','1BXY','ABXY')),
        ('PSU(2)_8', r'\mathrm{PSU}(2)_8', ['8','4','2','6'], su2(8,[0,8,4,2,6])),
        ('Izumi C3+6 equivariantization', r'(C_3+6)^{C_2}', syms,
         products('1','B','Y','X','1AB','XY','XY','1BXXXYYY','ABXXXYYY','1BXXXYYY')),
        ('PSU(2)_9', r'\mathrm{PSU}(2)_9', ['8','2','6','4'], su2(9,[0,8,2,6,4])),
        ('PSU(3)_4', r'\mathrm{PSU}(3)_4', ['(2,2)','(1,1)','(3,0)','(0,3)'],
         products('1AB','ABXY','BY','BX','1ABBXY','ABX','ABY','AY','1B','AX')),
        ('Rep(A5)', r'\Rep(A_5)', ['4','5','3',"3'"],
         products('1ABXY','ABBXY','ABY','ABX','1AABBXY','ABXY','ABXY','1BX','AB','1BY'))
    ]


def permuted(t, p):
    return bytes(t[p[i]][p[j]][p[k]] for i,j,k in product(I, repeat=3))


def canonical(t):
    return min(permuted(t, p) for p in RELABELINGS)


def check_rules(t):
    dual = []
    for i in I:
        ar = [t[i][j][0] for j in I]
        require(sorted(ar) == [0,0,0,0,1], ('unit coefficients', i))
        dual.append(ar.index(1))
    for i,j,k in product(I, repeat=3):
        value = t[i][j][k]
        require(type(value) is int and value >= 0, ('coefficient', i,j,k))
        require(t[0][i][j] == int(i == j), ('unit', i,j))
        require(dual[dual[i]] == i, ('involution', i))
        require(value == t[j][i][k] == t[dual[i]][k][j] == t[dual[i]][dual[j]][dual[k]],
                ('commutativity or duality', i,j,k))
        for h in I:
            require(sum(t[i][j][m]*t[m][k][h] for m in I) ==
                    sum(t[j][k][m]*t[i][m][h] for m in I), ('associativity',i,j,k,h))
    return dual


def mul(p, q):
    a = [0]*(len(p)+len(q)-1)
    for i,j in product(range(len(p)), range(len(q))):
        a[i+j] += p[i]*q[j]
    return a


def formal(t):
    """Casimir polynomial det(yI - sum_i N_i N_i^T) in descending order."""
    m = [[sum(t[i][j][k]*t[i][h][k] for i,k in product(I,repeat=2))
          for h in I] for j in I]
    poly = [0]*6
    for p in permutations(I):
        sign = (-1)**sum(i<j and p[i]>p[j] for i,j in product(I,repeat=2))
        a = [sign]
        for i in I:
            a = mul(a, [int(i == p[i]), -m[i][p[i]]])
        poly = [b+c for b,c in zip(poly,a)]
    return poly


# The comparison census stores its 17 model witnesses among 114
# candidate tensors. Each pair below is (zero-based witness index,
# permutation from this basis to the witness basis).
ID = (0,1,2,3,4)
C4 = (0,3,1,4,2)
WITNESSES = [
    (0,(0,1,4,3,2)), (1,C4), (6,ID), (53,C4), (96,C4), (98,ID),
    (16,ID), (8,ID), (3,ID), (13,(0,1,2,4,3)), (11,ID), (4,ID),
    (10,(0,1,2,4,3)), (67,ID), (14,(0,4,1,3,2)), (20,ID), (45,(0,3,4,1,2))
]


def dimension_data(n):
    """Return formula, floor, polynomial of D, parameter t and dimensions.

    Polynomials defining D are descending. For computation inside Z[t],
    use ascending coefficients. A pair (a,b) bounds 100*t.
    """
    lin = {1:[1,1,1,1,1], 2:[1,1,1,1,2], 3:[1,1,1,1,2], 4:[1,1,1,1,4],
           7:[1,1,1,3,3], 10:[1,1,2,2,2], 11:[1,1,2,3,3], 12:[1,1,2,3,3],
           17:[1,4,5,3,3]}
    if n in lin:
        D = sum(v*v for v in lin[n])
        return str(D), D, [1,-D], [0,1], (0,0), [[v] for v in lin[n]]
    if n in (5,6):
        return (r'16+8\sqrt2', 27, [1,-32,128], [-2,0,1], (141,142),
                [[1],[1],[1],[1],[2,2]])
    if n in (8,9):
        return '12', 12, [1,-12], [-3,0,1], (173,174), [[1],[1],[2],[0,1],[0,1]]
    if n == 13:
        return (r'15+5\sqrt5', 26, [1,-30,100], [-1,-1,1], (161,162),
                [[1],[1],[0,2],[1,1],[1,1]])
    if n == 14:
        return (r'48+24\sqrt3', 89, [1,-96,576], [-3,0,1], (173,174),
                [[1],[1],[2],[3,2],[3,2]])
    if n == 15:
        # t = 2 cos(pi/11), dimensions [1], [2], [3], [4], [5].
        return (r'11/(4\sin^2(\pi/11))', 34, [1,-55,847,-5324,14641,-14641],
                [-1,3,3,-4,-1,1], (191,192),
                [[1],[0,1],[-1,0,1],[0,-2,0,1],[1,0,-3,0,1]])
    if n == 16:
        # t = 2 cos(2 pi/7).
        return (r'7(1+2\cos(2\pi/7))^2', 35, [1,-42,245,-343],
                [-1,-2,1,1], (124,125), [[1],[0,1,1],[0,2,1],[1,1],[1,1]])
    raise ValueError(n)


def power_tests(t):
    """Every positive ordered product of power sums through degree six."""
    def multiply(x,y):
        return [sum(x[i]*y[j]*t[i][j][k] for i,j in product(I, repeat=2)) for k in I]

    powers = t[0]
    W = {}
    for n in range(1,7):
        W[n] = [sum(c) for c in zip(*powers)]
        powers = [multiply(x,y) for x,y in zip(powers,t[0])]
    answer = {}

    def visit(word,left,z):
        if word:
            answer[word] = z[0]
        for n in range(1,left+1):
            visit(word+(n,),left-n,multiply(z,W[n]))

    visit((),6,unit(0))
    return answer


def catalogue():
    out = []
    classes = set()
    tests = []
    for n, (label, tex, names, t) in enumerate(models(), 1):
        dual = check_rules(t)
        a = sum(i==dual[i] for i in I)
        b = sum(sum(t[i][j][k] for i,j in product(I,repeat=2))**2 for k in I)
        values = power_tests(t)
        require(len(values)==63 and (values[2,],values[1,1,1,1])==(a,b), ('power sums',n))
        tests.append(values)
        norm = sorted(sum(c*c for v in m for c in v) for m in t[1:])
        score = a*sum(x**3 for m in t for v in m for x in v)
        g = sum(sum(t[i][dual[i]]) == 1 for i in I)
        mu = max(x for m in t for v in m for x in v)
        require(g == [5,4,4,4,4,4,3,2,2,2,2,2,2,2,1,1,1][n-1], ('invertibles',n))
        require(mu == [1,1,1,3,4,4,2,1,1,1,1,1,1,3,1,2,2][n-1], ('multiplicity',n))
        poly = formal(t)
        value, floor, defining, modulus, bounds, dims = dimension_data(n)
        check_dimension(n, t, poly, floor, defining, modulus, bounds, dims)
        key = canonical(t)
        classes.add(key)
        pos, p = WITNESSES[n-1]
        require(p in RELABELINGS, ('permutation',n))
        out.append(dict(row=n, model=label, model_tex=tex, basis=list(LETTERS),
                        nonunit_labels=names, dual=dual, invertibles=g, multiplicity=mu,
                        self_dual_simples=a, end_W_squared=b, M24=values[2,4],
                        sorted_nonunit_norms_squared=norm, cube_sum_times_a=score,
                        dimension_tex=value, dimension_floor=floor,
                        dimension_polynomial=defining, formal_codegree_polynomial=poly,
                        parameter_polynomial=modulus[::-1], parameter_bounds_x100=list(bounds),
                        simple_dimension_polynomials=[d[::-1] for d in dims],
                        canonical_sha256=sha256(key).hexdigest(), witness_index=pos,
                        to_witness=list(p), N=t))
    require(len(classes)==len(out)==17, 'based classes')
    winners = {word for word in tests[0] if len({t[word] for t in tests})==17}
    require(winners=={(2,4),(4,2)}, 'least degree for a single power-sum test')
    for word,x,y,c in [((2,),2,4,3), ((2,2),8,12,35), ((2,2,2),4,7,441), ((6,),7,11,75)]:
        require(tests[x-1][word]==tests[y-1][word]==c, ('collision',word))
    require(len({(r['self_dual_simples'],r['end_W_squared']) for r in out})==17,
            'self-duality and squared norm')
    require([r['row'] for r in out if r['multiplicity']==4]==[5,6], 'multiplicity bound')
    require([r['row'] for r in out if r['dimension_floor']>=89]==[14], 'dimension bound')
    return out


def add(*terms):
    a = [0]*max(len(t) for t in terms)
    for t in terms:
        for i, v in enumerate(t):
            a[i] += v
    return a


def reduce_poly(p, modulus):
    q = p[:]
    while len(q) >= len(modulus):
        v = q[-1]
        for j,w in enumerate(reversed(modulus)):
            q[-j-1] -= v*w
        q.pop()
    while len(q)>1 and not q[-1]:
        q.pop()
    return q


def shift(p, v):
    """Ascending coefficients of p(v+y)."""
    q = [0]
    for c in reversed(p):
        q = add([c], mul(q,[v,1]))
    return q[:len(p)]


def check_dimension(n, t, poly, floor, defining, modulus, bounds, dims):
    """Certify all products in an ordered real embedding by exact arithmetic."""
    lo, hi = [Q(x,100) for x in bounds]
    if lo != hi:
        # The polynomial increases strictly to the right of lo.
        q = shift(modulus,lo)
        require(q[0]<0 and min(q[1:])>0 and shift(modulus,hi)[0]>0, ('parameter',n))
    else:
        require(modulus==[0,1] and lo==0, n)
    for v in dims:
        require(sum(c*(lo if c>0 else hi)**i for i,c in enumerate(v))>0, ('positivity',n))
    require(dims[0]==[1], ('unit dimension',n))
    for i,j in product(I,repeat=2):
        lhs = mul(dims[i], dims[j])
        rhs = add(*(mul([m],d) for m,d in zip(t[i][j],dims)))
        require(reduce_poly(lhs,modulus)==reduce_poly(rhs,modulus), ('dimension',n,i,j))
    D = reduce_poly(add(*(mul(v,v) for v in dims)),modulus)
    # Check the formulas for D as functions of the parameter.
    if n == 15:
        require(reduce_poly(mul(D,[4,0,-1]),modulus)==[11], n)
    else:
        formula = {5:[16,8], 6:[16,8], 13:[10,10], 14:[48,24], 16:[7,14,7]}
        require(D == formula.get(n,[floor]), ('formula',n))
    q = [0]
    for c in defining:
        q = reduce_poly(add(mul(q,D), [c]),modulus)
    require(q == [0] and reduce_poly(poly[::-1],defining[::-1])==[0],
            ('polynomial',n))
    # The Casimir has Perron root D. Bound every root of the cofactor by
    # the integer floor below the largest root of the displayed factor.
    q = shift(defining[::-1],floor)
    require(q[0]<=0 and min(q[1:])>0 and sum(q)>0, ('largest root',n))
    residual = poly[:]
    cofactor = []
    while len(residual)>=len(defining):
        c = residual[0]
        cofactor.append(c)
        for j,a in enumerate(defining):
            residual[j] -= c*a
        residual.pop(0)
    require(not any(residual) and min(shift(cofactor[::-1],floor))>=0, ('cofactor',n))


def compare(rows, path):
    earlier = json.loads(path.read_text(encoding='utf-8'))
    require({i for i,r in enumerate(earlier) if r.get('model')} ==
            {r['witness_index'] for r in rows}, 'model positions in comparison file')
    for r in rows:
        p = r['to_witness']
        old = earlier[r['witness_index']]['N']
        require(permuted(r['N'],ID)==permuted(old,p), ('witness',r['row']))
    print('All 17 models agree under the reported basis permutations.')


def printed(rows):
    """Check the displayed moments, model names and all ordered products."""
    end = DATA.with_name('end.tex').read_text(encoding='utf-8')
    for letter,field in [('a','self_dual_simples'),('b','end_W_squared'),('M_{2,4}','M24')]:
        entries = []
        for line in end.splitlines():
            if line.lstrip().startswith(letter+'&'):
                entries.extend(map(int,line.split('\\')[0].split('&')[1:]))
        require(entries==[r[field] for r in rows], ('printed moments',field))
    table = DATA.with_name('products.tex').read_text(encoding='utf-8')
    lines = [s[:-2].split(' & ') for s in table.splitlines() if s.split(' & ')[0].isdigit()]
    require(len(lines)==len(rows),'number of product rows')
    for line,r in zip(lines,rows):
        n = r['row']
        num,name,pair,moment,*products = line
        require(int(num)==n and name=='$'+r['model_tex']+'$',('model',n))
        require(pair==f"$({r['self_dual_simples']},{r['end_W_squared']})$" and
                moment=='$'+str(r['M24'])+'$', ('recognition data',n))
        require(len(products)==len(PAIRS), ('number of products',n))
        for (i,j),text in zip(PAIRS,products):
            value = [0]*5
            for term in text.strip('$').split('+'):
                value[LETTERS.index(term[-1])] += int(term[:-1] or '1')
            require(value==r['N'][i][j]==r['N'][j][i], ('printed product',n,i,j))


def main():
    arg = ArgumentParser(description=__doc__)
    arg.add_argument('--row', type=int, choices=range(1,18), help='show products for a row')
    arg.add_argument('--moment', type=int, metavar='M', help='look up M(2,4)')
    arg.add_argument('--pair', type=int, nargs=2, metavar=('A','B'), help='look up (a,b)')
    arg.add_argument('--export', type=Path, metavar='FILE', help='write a fresh JSON catalogue')
    arg.add_argument('--compare', type=Path, metavar='FILE', help='check an external bounded_witnesses.json')
    opts = arg.parse_args()
    rows = catalogue()
    if opts.export:
        opts.export.write_text(json.dumps(rows,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    else:
        require(json.loads(DATA.read_text(encoding='utf-8'))==rows,'rings.json differs')
        printed(rows)
    if opts.compare:
        compare(rows,opts.compare)
    if opts.row or opts.pair or opts.moment is not None:
        matches = [r for r in rows if (not opts.row or opts.row==r['row']) and
                   (opts.moment is None or opts.moment==r['M24']) and
                   (not opts.pair or opts.pair==[r['self_dual_simples'],r['end_W_squared']])]
        if not matches:
            arg.error('No matching model.')
        r = matches[0]
        print(f"{r['row']}. {r['model']}  M(2,4) = {r['M24']}  (a,b) = ({r['self_dual_simples']},{r['end_W_squared']})")
        print('A, B, X, Y =', ', '.join(r['nonunit_labels']))
        print('Duals =', ', '.join(LETTERS[i] for i in r['dual'][1:]))
        for i,j in PAIRS:
            terms = [(str(v) if v!=1 or k==0 else '')+(LETTERS[k] if k else '')
                     for k,v in enumerate(r['N'][i][j]) if v]
            print(LETTERS[i]+LETTERS[j], '=', ' + '.join(terms))
    else:
        print('17 based rings, 17 distinct pairs (a,b), 24 relabelings per tensor.')
        if not opts.export:
            print('All 170 displayed products and both recognition tables checked.')
        print('Only (2,4) and (4,2) distinguish all rows among 63 words through degree six.')
        print('2125 coefficients, all units and duals, 10625 associativity equations checked.')
        print('85 positive simple dimensions and all 17 Casimir polynomials verified exactly.')
        print('Maximum multiplicity 4 in rows 5 and 6. Maximum dimension 48+24 sqrt(3) in row 14.')


if __name__ == '__main__':
    main()
