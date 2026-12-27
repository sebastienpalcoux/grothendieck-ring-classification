"""Independent checks and lookup for the rank-four classification.

Python 3.9+ with no third-party packages. The proof in rank4.tex does not
rely on this file. Run python3 verify.py --help for entry points.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import product, permutations, combinations_with_replacement
from math import comb, isqrt, prod
from pathlib import Path
import json
import re

HERE = Path(__file__).resolve().parent
INDEX = range(4)
LETTERS = '1XYZ'
PRODUCTS = list(combinations_with_replacement(range(1, 4), 2))
TRIPLES = list(combinations_with_replacement(range(1, 4), 3))


def require(condition, msg):
    if not condition:
        raise ValueError(msg)


def decode(digits, a):
    """T_ijk is symmetric. N_ij^k = T_{ij,k*} with the prescribed duality."""
    if isinstance(digits, str):
        require(re.fullmatch('[0-9]{10}', digits), digits)
        digits = list(map(int,digits))
    require(a in (2,4) and len(digits)==10 and
            all(type(x) is int and x>=0 for x in digits), (digits,a))
    dual = (0, 1, 2, 3) if a == 4 else (0, 1, 3, 2)
    t = dict(zip(TRIPLES, map(int, digits)))
    for i in INDEX:
        for j in INDEX:
            t[tuple(sorted([0, i, j]))] = int(i == dual[j])
    return [[[t[tuple(sorted([i, j, dual[k]]))] for k in INDEX]
             for j in INDEX] for i in INDEX]


def ring(*rules):
    """Six nonunit products XX, XY, XZ, YY, YZ, ZZ in that order."""
    require(len(rules) == 6, rules)
    t = [[[0]*4 for _ in INDEX] for _ in INDEX]
    for i in INDEX:
        t[0][i][i] = t[i][0][i] = 1
    for (i, j), word in zip(PRODUCTS, rules):
        require(set(word) <= set(LETTERS), word)
        t[i][j] = t[j][i] = [word.count(v) for v in LETTERS]
    return t


def near(m):
    return ring('1YZ'+'X'*m, 'X', 'X', 'Z', '1', 'Y')


def even(level, labels):
    return [[[int(abs(i-j) <= k <= min(i+j, 2*level-i-j))
              for k in labels] for j in labels] for i in labels]


def unitary_models():
    """Products from the constructions. The even SU(2) labels are highest weights."""
    return [
        ('Vec(C2 x C2)', 'u, v, uv', ring('1','Z','Y','1','X','1')),
        ('Vec(C4)', 'g^2, g, g^3', ring('1','Z','Y','X','1','X')),
        ('TY(C3)', 'rho, g, g^2', near(0)),
        ('Fib x Vec(C2)', 'g, F, gF', ring('1','Z','Y','1Y','XZ','1Y')),
        ('Rep(D10)', 'sign, V1, V2', ring('1','Y','Z','1XZ','YZ','1XY')),
        ('Fib x Fib', 'F, H, FH', ring('1X','Z','YZ','1Y','XZ','1XYZ')),
        ('PSU(2)_6', '6, 2, 4', even(6, [0,6,2,4])),
        ("S' even part", 'g, rho, rho*', ring('1','Z','Y','XYZ','1YZ','XYZ')),
        ('PSU(2)_7', '6, 4, 2', even(7, [0,6,4,2])),
        ('Rep(A4)', 'rho, g, g^2', near(2)),
        ('Haagerup H1', 'mu, eta, nu', ring('1Z','YZ','XYZ','1XYZ','XYZZ','1XYYZZ')),
        ('2D2 even part', 'g, rho, g rho', ring('1','Z','Y','1YYZZ','XYYZZ','1YYZZ')),
        ('Near(C3,3)', 'rho, g, g^2', near(3)),
        ('E8 even part', 'tau, A, B', ring('1X','Z','YZ','1YZ','XYZZ','1XYYZZZ')),
        ('Near(C3,6)', 'rho, g, g^2', near(6))]


def duality(t):
    out = []
    for i in INDEX:
        col = [t[i][j][0] for j in INDEX]
        require(sorted(col) == [0,0,0,1], 'invalid unit multiplicities')
        out.append(col.index(1))
    return out


def encode(t):
    u = duality(t)
    return ''.join(str(t[i][j][u[k]]) for i,j,k in TRIPLES)


def canonical(t):
    return min(tuple(t[p[i]][p[j]][p[k]] for i,j,k in product(INDEX, repeat=3))
               for p in [(0,)+v for v in permutations((1,2,3))])


def diagnostics(t, a):
    """Sorted squared Frobenius norms of nonunit matrices and the weighted cube sum."""
    lengths = sorted(sum(x*x for v in m for x in v) for m in t[1:])
    h = a*sum(x**3 for m in t for v in m for x in v)
    return lengths, h


def invariants(t):
    u = duality(t)
    for i,j,k in product(INDEX, repeat=3):
        require(t[i][j][k] == t[j][i][k] == t[u[i]][k][j] == t[u[i]][u[j]][u[k]],
                ('duality', i,j,k))
        require(t[0][i][j] == int(i==j), ('unit',i,j))
        require(t[i][j][k] >= 0, ('coefficient',i,j,k))
        for l in INDEX:
            require(sum(t[i][j][r]*t[r][k][l] for r in INDEX)
                    == sum(t[j][k][r]*t[i][r][l] for r in INDEX),
                    ('associativity',i,j,k,l))
    n_invertible = sum(sum(t[i][u[i]]) == 1 for i in INDEX)
    mu = max(t[i][j][k] for i,j,k in product(INDEX,repeat=3))
    a = sum(u[i]==i for i in INDEX)
    b = sum(sum(t[i][j][k] for i,j in product(INDEX,repeat=2))**2 for k in INDEX)
    return n_invertible, mu, a, b


# All polynomials are in descending coefficient order.
def mul(*factors):
    p = [1]
    for f in factors:
        s = [0]*(len(p)+len(f)-1)
        for i,j in product(range(len(p)),range(len(f))):
            s[i+j] += p[i]*f[j]
        p = s
    return p


def formal_polynomial(t):
    """det(y I - sum_i N_i N_i^T), by permutation expansion."""
    m = [[sum(t[i][j][k]*t[i][l][k] for i,k in product(INDEX, repeat=2))
          for l in INDEX] for j in INDEX]
    out = [0]*5
    for p in permutations(INDEX):
        sign = (-1)**sum(i<j and p[i]>p[j] for i,j in product(INDEX,repeat=2))
        term = mul(*[[int(i==p[i]),-m[i][p[i]]] for i in INDEX])
        out = [a+sign*b for a,b in zip(out,term)]
    return out


def shift(poly, w):
    """Return p(w+t), suitable for a rational test to the right of all roots."""
    deg = len(poly)-1
    return [sum(poly[deg-i]*comb(i,j)*w**(i-j) for i in range(j,deg+1))
            for j in range(deg,-1,-1)]


# Printed dimensions, monic defining polynomial of D, integer floor, and remaining factors.
def dimension_data():
    return [
        ('4', [1,-4],4,[[1,-4]]*3),
        ('4', [1,-4],4,[[1,-4]]*3),
        ('6', [1,-6],6,[[1,-6],[1,-3],[1,-3]]),
        (r'5+\sqrt5', [1,-10,20],7,[[1,-10,20]]),
        ('10',[1,-10],10,[[1,-2],[1,-5],[1,-5]]),
        (r'(15+5\sqrt5)/2',[1,-15,25],13,[[1,-5]]*2),
        (r'8+4\sqrt2',[1,-16,32],13,[[1,-4]]*2),
        (r'8+4\sqrt2',[1,-16,32],13,[[1,-4]]*2),
        (r'\delta_7',[1,-27,162,-243],19,[[1,-3]]),
        ('12',[1,-12],12,[[1,-4],[1,-3],[1,-3]]),
        (r'(39+9\sqrt{13})/2',[1,-39,117],35,[[1,-3]]*2),
        (r'20+8\sqrt5',[1,-40,80],37,[[1,-4]]*2),
        (r'(21+3\sqrt{21})/2',[1,-21,63],17,[[1,-3]]*2),
        (r'\delta_E',[1,-45,375,-1125,1125],35,[]),
        (r'24+12\sqrt3',[1,-48,144],44,[[1,-3]]*2)]


def check_dimension(t, poly, floor, rest):
    require(formal_polynomial(t) == mul(poly,*rest), ('formal polynomial',poly))
    # D is the largest real root by Perron domination. The shifted polynomial
    # has positive nonconstant coefficients and nonpositive constant term.
    q = shift(poly, floor)
    require(all(a > 0 for a in q[:-1]) and q[-1] <= 0 and sum(q)>0,
            ('root interval',poly))
    for g in rest:
        require(g == poly or min(shift(g, floor))>=0, ('remaining factors',g))
    if len(poly)==3:
        # Each positive quadratic root is (-B+sqrt(B^2-4C))/2.
        _, B, C = poly
        delta = B*B-4*C
        require(delta>0 and isqrt(delta)**2 != delta, 'quadratic discriminant')
    if len(poly)>3:
        require(min(shift(poly,36))>0, 'bound by 36')


def table_rows():
    text = (HERE/'rank4.tex').read_text(encoding='utf-8')
    rows = []
    for line in text.splitlines():
        if r'\digits{' not in line:
            continue
        v = [s.strip() for s in line.split('&')]
        require(len(v)==8, line)
        code = re.fullmatch(r'\\digits\{(\d{10})\}\\\\',v[7])
        require(code, line)
        rows.append((int(v[0]),v[1],tuple(map(int,v[2:6])),v[6].strip('$'),code[1]))
    require(len(rows)==15, 'row count')
    return rows


def catalogue():
    answer = []
    classes = set()
    for row, model, dim in zip(table_rows(), unitary_models(), dimension_data()):
        n, model_tex, invari, printed, code = row
        name, labels, m = model
        value, poly, floor, rest = dim
        require(n==len(answer)+1 and printed==value, ('row order or dimension',n))
        t = decode(code, invari[2])
        require(t == m and code == encode(m), ('multiplication',n))
        g, mu, a, b = invariants(t)
        require((g,mu,a,b)==invari, ('invariants',n))
        check_dimension(t, poly, floor, rest)
        classes.add(canonical(t))
        lengths, h = diagnostics(t, a)
        answer.append(dict(row=n, model=name, model_tex=model_tex, basis=list(LETTERS),
                           nonunit_labels=labels.split(', '), dual=duality(t), digits=code,
                           invertibles=g, multiplicity=mu, self_dual_simples=a,
                           end_W_squared=b, sorted_nonunit_norms_squared=lengths, cube_sum_times_a=h,
                           dimension_tex=value, dimension_floor=floor,
                           dimension_polynomial=poly, formal_codegree_polynomial=mul(poly,*rest),
                           N=t))
    require(len(classes)==len(answer)==15, 'based classes')
    require(sum(r['self_dual_simples']==4 for r in answer)==9, 'duality counts')
    by_pair = {(r['self_dual_simples'],r['end_W_squared']) for r in answer}
    require(len(by_pair)==15, 'recognition')
    require(len({e['cube_sum_times_a'] for e in answer})==15, 'weighted cube sums')
    require(len({(e['self_dual_simples'],tuple(e['sorted_nonunit_norms_squared']))
                 for e in answer})==15, 'norm profiles')
    require(max(r['multiplicity'] for r in answer[:-1])<6==answer[-1]['multiplicity'],
            'sharp multiplicity')
    require(max(r['dimension_floor'] for r in answer[:-1])<44==answer[-1]['dimension_floor'],
            'sharp dimension')
    return answer


def radical(T, C):
    disc = T*T-4*C
    coeff = max(k for k in range(1, isqrt(disc)+1) if disc%(k*k)==0)
    r = disc//(coeff*coeff)
    half = T%2 or coeff%2
    if not half:
        T, coeff = T//2, coeff//2
    raw = str(T) + '+' + (str(coeff) if coeff>1 else '') + r'\sqrt'
    raw += str(r) if r<10 else '{'+str(r)+'}'
    return '('+raw+')/2' if half else raw


def check_formulas(rows):
    for entry in rows:
        poly = entry['dimension_polynomial']
        if len(poly)==2:
            require(str(-poly[1])==entry['dimension_tex'], 'integer dimension')
        if len(poly)==3:
            require(radical(-poly[1],poly[2])==entry['dimension_tex'], 'quadratic formula')
    tex = (HERE/'rank4.tex').read_text(encoding='utf-8')
    for i in (8,13):
        p = rows[i]['dimension_polynomial']
        m = len(p)-1
        formula = 't^'+str(m)
        for power, c in zip(range(m-1,-1,-1), p[1:]):
            formula += f'{c:+d}' + ('t^'+str(power) if power>1 else 't' if power else '')
        require('$'+formula+'$' in tex, 'caption polynomial')


def check_small_calculations():
    # Degree two. The first four positive quadratic discriminants are 5, 8, 12, 13.
    quadratic = [5,8,12,13]
    require([c for c in quadratic if c*81 <= 9*(81+12)]==[5,8], 'three invertibles')
    require(all((m*m+12)%5 for m in range(5)) and all((2*m*m-3)%9 for m in range(9)),
            'near-group residues')
    require([m for m in range(1,5)
             if any(c*m*m<=4*(m*m+4) and (m*m+4)%c==0 for c in quadratic)] == [1,2,4],
            'transitive action')
    require([n*n-4 for n in range(3,7)]==[5,12,21,4*8], 'quadratic units')
    require(all(c%(n+2)==0 for n,c in enumerate([5,12,21,8],3)), 'unit divisibility')
    require(Q(4*8,8**2-8)==Q(4,7)<Q(6,10), 'exceptional pair')
    require(Q(1,8)+Q(4,6**2)<Q(1,4) and 5*6**2>80, 'rational codegrees')
    require([c for c in quadratic if c%3==1]==[13] and 13*6**2>9*(6**2+4),
            'Haagerup parameter')
    # Degree three.
    for f, c, norm in [(7,7,1),(6,7,4),(4,9,81)]:
        s = f-1
        require(Q(s*s,12)-Q(f*f,3*c)>=Q(4,s*norm), 'cubic interval')
    require(105 < Q(47,21)*49 and Q(9,4)*49 + Q(4,3) < 112, 'multiples of seven')
    require(9*Q(21,47)<5 and 4*(Q(47,21)*196-5)>1728, 'cubic lower bound')
    x = Q(1,1728)
    require(4*x/3==Q(1,36)**2 and 5*x+Q(1,36)<Q(1,32), 'twist contradiction')
    choices = [(r,j,m,p) for r,j,m,p in product(range(6),repeat=4)
               if j>0 and 10+4*(r*r+(r+1)**2)+12*j*j+3*(m*m+(m+1)**2)+p*p==30]
    require(choices==[(0,1,0,1)], 'cubic tensor')
    require([D for D in range(22,43,4) if 36%(D-6)==0]==[42], 'fixed objects')
    require([(p,r) for p in (2,4,6) for r in (2,4,6)
             if p<=r and 2+p*p+r*r==42] == [(2,6)], 'dimension sum')


def check_conductors():
    def upper(n, d):
        h = 100_000
        return Q(1+isqrt((n*h*h)//d), h)
    def S(c):
        return sum(upper(1,d) for d in c)
    def T(c):
        return sum(upper(1 if d%2 else 4,d) for d in c)
    # These are lower bounds on the sorted conductors in the proof.
    # For T, sort by decreasing Fourier bound instead.
    ec = [(5,8,40), (8,12,17), (5,20,20), (8,16,16)]
    require(min(map(prod, ec)) >= 1600 and max(map(S,ec)) < Q(96,100), 'even sums')
    require(max(map(T,ec+[(8,12,24)])) < Q(172,100), 'even T')
    require((1-upper(1,2))/2 > Q(14,100), 'even pairs')
    oc = [(5,15,15), (13,15,15), (5,13,65), (13,17,21)]
    require(max(map(S,oc)) < 1-Q(4,120), 'odd sums')
    require((1-max(upper(1,5),upper(2,15)))/2>Q(1,4), 'odd pairs')
    for nums, d, bound in [((1,13,18,68),100,6400), ((1,29,30,60),120,4000)]:
        require(sum(nums)==d and sorted(nums)==list(nums) and d**4<bound*prod(nums),
                'conjugate product')
    from math import gcd
    phi = lambda n: sum(gcd(k,n)==1 for k in range(n))
    require([m for m in range(1,29,2) if phi(m)%8==0]==[15,17], 'odd cyclic')
    require([m for m in range(2,17,2) if phi(m)%8==0]==[16], 'even cyclic')
    require(min(5*13*65, 13*17*21, 5*29**2, 17**3)>4000, 'odd discriminants')


def check_quartic_basis(t):
    """Arithmetic in the ordered basis u(1),u(2),u(4),u(8), u(j)=zeta^j+zeta^-j."""
    exps = (1,2,4,8)
    basis = [tuple(int(i==j) for j in INDEX) for i in INDEX]
    one = (1,1,1,1)
    def add(*terms):
        return tuple(map(sum,zip(*terms)))
    def scale(n, a):
        return tuple(n*c for c in a)
    def u(k):
        k = min(k%15, (-k)%15)
        if k in (1,2,4,7):
            return basis[(1,2,4,7).index(k)]
        # u(5)=-1 and u(k+5)+u(k)+u(k-5)=0
        return {0:scale(2,one), 3:(0,-1,0,-1), 5:scale(-1,one), 6:(-1,0,-1,0)}[k]
    def times(a, b):
        return add(*(scale(a[i]*b[j], add(u(x+y),u(x-y)))
                     for i,x in enumerate(exps) for j,y in enumerate(exps)))
    require([sum(times(basis[0],b)) for b in basis]==[9,-1,-6,-1], 'period traces')
    p, a = add(basis[0],basis[2]), add(one,scale(-1,basis[3]))
    v = [one,p,a,times(p,a)]
    require(v[-1]==add(a,basis[0]), 'quartic factorization')
    for i,j in product(INDEX,repeat=2):
        z = times(v[i],v[j])
        require(z[-1]==int(i==j), 'orthonormality')
        require(z==add(*(scale(t[i][j][k],v[k]) for k in INDEX)), 'E8 tensor')


def formula(col, tex=False):
    def term(n, name):
        if name=='1':
            return str(n)
        return (str(n) if n>1 else '') + name
    return ('+' if tex else ' + ').join(term(n, name) for n,name in zip(col,LETTERS) if n)


def sheet_lines(rows):
    for e in rows:
        n = e['row']
        yield ' & '.join([str(n), e['model_tex'], f"$({e['self_dual_simples']},{e['end_W_squared']})$"]
                         + ['$'+formula(e['N'][i][j],True)+'$' for i,j in PRODUCTS]) + r'\\'


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--row', type=int, choices=range(1,16), help='show the six products in one row')
    parser.add_argument('--pair', type=int, nargs=2, metavar=('A','B'),
                        help='look up (a,b) among the fifteen classified rings')
    parser.add_argument('--score', type=int, metavar='H', help='look up a weighted cube sum')
    parser.add_argument('--export', action='store_true',
                        help='regenerate rings.json and print the LaTeX product rows')
    opts = parser.parse_args()
    rows = catalogue()
    check_formulas(rows)
    check_small_calculations()
    check_conductors()
    check_quartic_basis(rows[13]['N'])
    data = HERE/'rings.json'
    if opts.export:
        data.write_text(json.dumps(rows, indent=2, ensure_ascii=False)+'\n', encoding='utf-8')
        print('\n'.join(sheet_lines(rows)))
        return
    require(json.loads(data.read_text(encoding='utf-8'))==rows, 'rings.json differs')
    source = (HERE/'products.tex').read_text(encoding='utf-8')
    expected = list(sheet_lines(rows))
    require([s for s in source.splitlines() if re.match(r'^\d+ & ',s)]==expected,
            'products.tex differs from the manuscript')
    if opts.row or opts.pair or opts.score is not None:
        selected = [e for e in rows if (not opts.row or e['row']==opts.row) and
                    (opts.score is None or e['cube_sum_times_a']==opts.score) and
                    (not opts.pair or [e['self_dual_simples'],e['end_W_squared']]==opts.pair)]
        if not selected:
            parser.error('No matching row among the fifteen rings')
        e = selected[0]
        print(f"{e['row']}. {e['model']}    (a,b) = ({e['self_dual_simples']},{e['end_W_squared']})")
        print('h =', e['cube_sum_times_a'], '   Sorted L =', e['sorted_nonunit_norms_squared'])
        print('X, Y, Z =', ', '.join(e['nonunit_labels']))
        print('Duals =', ', '.join(LETTERS[i] for i in e['dual'][1:]))
        for i,j in PRODUCTS:
            print(LETTERS[i]+LETTERS[j], '=',formula(e['N'][i][j]))
    else:
        print('15 rows agree with their models, the product sheet and rings.json.')
        print('All 960 coefficients and 3840 associativity equations checked.')
        print('15 based isomorphism classes and 15 distinct pairs (a,b).')
        print('9 self-dual rings, 6 rings with a nontrivial dual pair.')
        print('All 15 characteristic polynomials and displayed dimensions verified.')
        print('Both sharp bounds are attained only in row 15.')
        print('Selected arithmetic in degrees 2, 3 and 4 and the E8 period basis verified.')


if __name__ == '__main__':
    main()
