#!/usr/bin/env python3
"""Generate the linked reference tables from the verified JSON tensors.

Run python3 tables.py > tables.tex to rebuild the TeX file, or use --check.
Uses polynomial quotients for exact verification of the displayed dimension formulas.
"""
from argparse import ArgumentParser
from itertools import combinations, product
from math import gcd, isqrt
import json
from pathlib import Path
import re
from functools import cache

ROOT = Path(__file__).resolve().parent
I = range(7)
QUANTUM = {8: 8, 9: 8, 12: 14, 13: 15, 23: 22}


@cache
def cyclotomic(n):
    """Coefficients low to high, using the divisors of n."""
    P=[-1]+[0]*(n-1)+[1]
    for k in range(1,n):
        if n%k==0:
            F=cyclotomic(k)
            Q=[0]*(len(P)-len(F)+1)
            for i in reversed(range(len(Q))):
                Q[i]=P[i+len(F)-1]
                for j,a in enumerate(F):
                    P[i+j]-=Q[i]*a
            assert not any(P)
            P=Q
    return tuple(P)


def reduce_poly(v,F):
    P=list(v)
    while len(P)>=len(F):
        top=P.pop()
        for j,b in enumerate(reversed(F[:-1]),1):
            P[-j]-=top*b
    return tuple(P+[0]*(len(F)-1-len(P)))


def linear(*terms):
    return tuple(sum(t*x[j] for t,x in terms) for j in range(len(terms[0][1])))


def multiply(x,y,F):
    P=[0]*(len(x)+len(y)-1)
    for i,a in enumerate(x):
        for j,b in enumerate(y):
            P[i+j]+=a*b
    return reduce_poly(P,F)


def root_test(poly,x,den,F):
    """Evaluate den^n poly(x/den) by Horner's rule."""
    one=reduce_poly([1],F)
    y=linear((0,one))
    for i,c in enumerate(poly):
        y=linear((1,multiply(y,x,F)),(den**i*c,one))
    assert not any(y)


def algebraic(coeffs):
    """Return the coefficients of twice the dimension, its radicand and a TeX expression."""
    if len(coeffs)==2:
        return (-2*coeffs[1],0),None,str(-coeffs[1])
    assert len(coeffs)==3 and coeffs[0]==1
    _,b,c=coeffs
    disc=b*b-4*c
    u=max(i for i in range(1,isqrt(disc)+1) if disc%(i*i)==0)
    f=gcd(2,gcd(b,u))
    a,scale,d=-b//f,u//f,disc//(u*u)
    assert a>=0 and d>1
    expr=(str(a)+'+' if a else '')+(str(scale) if scale!=1 else '')+r"\sqrt{"+str(d)+'}'
    if f==1:
        expr='('+expr+')/2'
    return (-b,u),d,expr


def dimensions(r):
    no,N=r['number'],r['N']
    polys=r['simple_FPdim_minpolys']
    # Work with twice the simple dimensions and four times D.
    if no in QUANTUM:
        n=QUANTUM[no]
        F=cyclotomic(2*n)
        one=reduce_poly([1],F)
        # For z = exp(pi*i/n), [j] = z^(j-1) + z^(j-3) + ... + z^(1-j).
        def qint(j):
            coeff=[0]*(2*n)
            for e in range(1-j,j,2):
                coeff[e%(2*n)]+=1
            return reduce_poly(coeff,F)
        assert not any(qint(n))
        ix=list(range(1,8)) if n==8 else list(range(1,14,2))
        if n==22:
            ix[-1]=11
        ds,expr=[],[]
        for j in ix:
            half=n==22 and j==11
            ds.append(linear((1 if half else 2,qint(j))))
            expr.append('1' if j in (1,n-1) else '['+str(j)+']'+('/2' if half else ''))
        D=linear(*[(1,multiply(x,x,F)) for x in ds])
        sin2=linear((4,one),(-1,multiply(qint(2),qint(2),F)))
        assert multiply(D,sin2,F)==linear(({8:8,14:4,15:4,22:2}[n]*n,one))
        if n==8:
            assert D==linear((32,multiply(qint(2),qint(2),F)))
            assert r["global_FPdim_tex"]==r"16+8\sqrt2"
        else:
            assert r["global_FPdim_tex"]=='L_{'+str(n)+'}'+('/2' if n==22 else '')
        note=r'$[j]=\sin(j\pi/'+str(n)+r')/\sin(\pi/'+str(n)+r')$'
    else:
        ds,fields,expr=zip(*(algebraic(p) for p in polys))
        two_D,d,formula=algebraic(r['global_FPdim_minpoly'])
        assert formula==re.sub(r'\\sqrt([0-9])',r'\\sqrt{\1}',r["global_FPdim_tex"])
        fields=set(fields+(d,))-{None}
        assert len(fields)<=1
        F=(-next(iter(fields),2),0,1)
        D=linear((2,two_D))
        assert linear(*[(1,multiply(x,x,F)) for x in ds])==D
        note={5:r'$r=-1$ on $C_8$',6:r'$r=3$ on $C_8$',
              26:r'$G=Q_8\rtimes S_3$',27:r'$G=Q_8\rtimes S_3$'}.get(no,'')
    # All dimensions used above are positive. The equations therefore
    # give the unique Perron character on this based ring.
    for x,p in zip(ds,polys):
        root_test(p,x,2,F)
    root_test(r["global_FPdim_minpoly"],D,4,F)
    for i,j in product(I,repeat=2):
        assert multiply(ds[i],ds[j],F)==linear(*[(2*c,x) for c,x in zip(N[i][j],ds)])
    return expr,note


def poly_tex(v):
    assert v[0]==1
    result=''
    for k,c in enumerate(v):
        e = len(v)-k-1
        if c:
            result += ('-' if c<0 else '+' if k else '')
            result += str(abs(c)) if not e or abs(c)!=1 else ''
            result += ('x' if e else '')+('^{'+str(e)+'}' if e>1 else '')
    return result


def codegrees(r):
    out=[]
    for n in sorted({z['n'] for z in r['formal_codegrees']}):
        parts=[(poly_tex(z['minpoly']),z['copies']) for z in r['formal_codegrees'] if z['n']==n]
        expr=''.join(('('+p+')' if k>1 or len(parts)>1 else p)+('^{'+str(k)+'}' if k>1 else '')
                     for p,k in parts)
        out.append('P_{'+str(n)+'}(x)='+expr)
    return r'\qquad '.join(out)


def cycles(p):
    seen=set()
    out=[]
    for x in I:
        if x in seen or p[x]==x:
            continue
        s=[]
        while x not in seen:
            seen.add(x)
            s.append(str(x))
            x=p[x]
        out.append('('+r'\,'.join(s)+')')
    return ''.join(out)


def generators(r):
    group = {tuple(p) for p in r['based_automorphisms']}
    one = tuple(I)
    if len(group)==1:
        return r'\text{trivial}'
    for k in range(1,4):
        for v in combinations(sorted(group-{one}),k):
            sub = {one}
            while True:
                h = sub | {tuple(p[q[i]] for i in I) for p in v for q in sub}
                if h == sub:
                    break
                sub = h
            if sub == group:
                return r'\langle '+r',\,'.join(cycles(p) for p in v)+r'\rangle'
    raise AssertionError('No short generators')


def labels(s):
    return r'\{'+','.join(map(str,s))+r'\}'


def classification(r):
    if len(r['global_FPdim_minpoly'])>2:
        return 'Irrational global dimension'
    return 'Integral' if all(len(p)==2 for p in r['simple_FPdim_minpolys']) else 'Strictly weakly integral'


def example(r):
    # In the three noncommutative rings, show both orders side by side.
    N = r['N']
    def label(i):
        return 'X_'+str(i) if i else r'\mathbf1'
    def term(i,c):
        return label(i) if c == 1 else str(c) + (label(i) if i else '')
    def formula(i,j):
        return label(i)+label(j)+'='+ '+'.join(term(k,c) for k,c in enumerate(N[i][j]) if c)
    if not r['commutative']:
        pairs=[(i,j) for i,j in combinations(range(1,7),2) if N[i][j]!=N[j][i]]
        i,j=min(pairs,key=lambda p: (len(formula(*p))+len(formula(*p[::-1])),p))
        return formula(i,j)+r',\qquad '+formula(j,i)
    pairs=[(i,j) for i in range(1,7) for j in range(i,7) if max(N[i][j])==r['multiplicity']]
    i,j=max(pairs,key=lambda t:(sum(c>0 for c in N[t[0]][t[1]]),-len(formula(*t))))
    return formula(i,j)



def texcmd(name, *args):
    return '\\'+name+''.join('{'+str(a)+'}' for a in args)


def arr(items):
    return ' & '.join(map(str,items))+r'\\'


def matrix(r,i):
    mu = r['multiplicity']
    def cell(x):
        if x==0:
            return r'\blank'
        if x>1 and x==mu:
            return texcmd('peak',x)
        return str(x)
    lines=[arr([texcmd('rowlabel',j)]+[cell(x) for x in r['N'][i][j]]) for j in I]
    return texcmd('fusionblock',i,'\n'+'\n'.join(lines)+'\n')


def profile(r):
    i = r['number']
    ds, note = dimensions(r)
    inv = [j for j in I if ds[j]=='1']
    assert all((sum(sum(row) for row in r['N'][j])==7)==(j in inv) for j in I)
    sub = [labels(l) for l in r['fusion_subrings'] if len(l) not in (1,7)]
    flags = []
    if not sub: flags.append('Simple')
    if len(inv)==1: flags.append('Perfect')
    if r['admits_fiber_functor']: flags.append('Fiber functor')
    comm = 'Commutative' if r['commutative'] else 'Noncommutative'
    g = r['grading_components']
    L = [texcmd('profile',f'{i:02}',r['model_tex'],r['id'],classification(r),comm,
                r['global_FPdim_tex'],r['multiplicity'],note),
         texcmd('objects','\n'+'\n'.join(
           [arr([r'\objname{'+name+'}']+[fmt(v) for v in data])
            for name,data,fmt in (
               ('Basis', I, lambda j: '$X_'+str(j)+'$'),
               ('Dual', r['duality'], lambda j: '$X_'+str(j)+'$'),
               ('FP dimension', ds, lambda v: '$'+v+'$'),
               ('Coefficient in $W$',r['square_sum'], str)
            )])+'\n'),
         r'\sectionline{Left multiplication}{$X_iX_j=\sum_k (N_i)_{jk}X_k$}']
    for u in (1,4):
        L.append('\\hbox to\\linewidth{%\n'+'\\hfill%\n'.join(matrix(r,j)
                 for j in range(u,u+3))+'}\n\\vskip 10pt')
    L.append(texcmd('exampleline',example(r)))
    L.append(texcmd('sectionline','Structure and recognition',r'\quad '.join(flags)))
    def detail(k,x):
        L.append(texcmd('detail',k,'$'+x+'$'))
    detail('Invertible labels',labels(inv))
    detail('Based symmetries',generators(r)+r'\qquad \text{order }'+str(len(r['based_automorphisms'])))
    detail('Universal grading',r'\text{trivial}' if len(g)==1 else
           'C_{'+str(len(g))+'}'+r'\qquad '+r'\ \vert\ '.join(map(labels,g)))
    detail('Proper subrings',r'\quad '.join(sub) if sub else r'\text{none beyond the unit}')
    mf = r['multiplicity_free_generators']
    detail('Simple generators',labels(r['simple_generators'])+r'\qquad \text{multiplicity-free }\ '
           +(labels(mf) if mf else r'\text{none}'))
    e = r['symmetric_center_FPdims']
    detail('Braiding',r'\text{possible symmetric center dimensions }\ '+labels(e)
           if e else r'\text{none}')
    detail('Codegrees',codegrees(r))
    detail('Unit moments',r'\qquad '.join('m_'+str(j+1)+'='+str(v)
                                         for j,v in enumerate(r['unit_moments'])))
    L.append(texcmd('nav',f'{i-1:02}',f'{i+1:02}',f'{i:02}'))
    return '\n'.join(L)



def generator_index(items):
    entries = []
    for r in items:
        for g in r["generator_orbits"]:
            c1,c2,c4 = g["traces_1_2_4"]
            entries.append((g["trace_I_plus_M_4"],c2,c4,c1,r["number"],g["labels"],r["unit_moments"][0],
                            g["support_threshold"],g["unit_14"]))
    entries.sort()
    assert len(entries)==70 and entries[33][0]!=entries[34][0]
    out=[]
    for page,start,end,nav in [(1,0,34,r'Next generators $\rightarrow$'),
                               (2,34,70,r'$\leftarrow$ Previous generators')]:
        body=[]
        for j,(h,c2,c4,c1,n,labs,m1,a,b) in enumerate(entries[start:end]):
            if j%2==0:
                body.append(r'\rowcolor{fog}')
            body.append(arr([h,c2,c4,c1,texcmd('refno',f'{n:02}'),
                             ', '.join(map(str,labs)),m1,a,b]))
        out.append(texcmd('graphs',page,start+1,end,3-page,nav,'\n'+'\n'.join(body)+'\n'))
    return '\n'.join(out)


def render():
    items=json.loads((ROOT/'realized_rings.json').read_text())['rings']
    assert [r['number'] for r in items]==list(range(1,34))
    assert all(len(r['grading_components']) in (1,2,7)
               and r['grading_components'][0]==r['adjoint_subring'] for r in items)
    rows=[]
    for r in items:
        i=r['number']
        if i%2: rows.append(r'\rowcolor{fog}')
        rows.append(arr([texcmd('refno',f'{i:02}'),r['model_tex'],
                       '$'+r['global_FPdim_tex']+'$',r['multiplicity'],
                       'C' if r['commutative'] else r'\peak{N}',
                       '$'+','.join(map(str,r['symmetric_center_FPdims']))+'$'
                       if r['symmetric_center_FPdims'] else r'\textcolor{muted}{--}',*r['unit_moments']]))
    template=(ROOT/'tables-layout.tex').read_text()
    template=template.replace('%!generators',generator_index(items))
    return template.replace('%!rows','\n'.join(rows)).replace('%!pages',
               '\n'.join(profile(r) for r in items))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O.')
    p=ArgumentParser(description=__doc__)
    p.add_argument('--check', action='store_true', help='compare with the distributed TeX file')
    args=p.parse_args()
    result=render()
    if args.check:
        assert (ROOT/'tables.tex').read_text()==result
        print('All 33 entries and 1617 dimension product identities agree.')
    else:
        print(result,end='')

