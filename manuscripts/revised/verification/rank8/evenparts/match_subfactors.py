"""Identify the eight based rings from the character displays in rank8.tex.

Only Python's standard library is used. The input on the classification side
is the LaTeX source, never the list of rings or a census. On the construction
side use the output of the companion paper's verify.py.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json
import re
import sys

HERE = Path(__file__).resolve().parent
# The reproduction archive includes the four source inputs locally.
ROOT = HERE / "inputs" if (HERE / "inputs").is_dir() else HERE.parents[2]
PAPER = ROOT / "rank8.tex"
DATA = ROOT / "rank8-subfactors" / "verification"
I = range(8)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def transpose(a):
    return list(zip(*a))


def combine(v, rows):
    return tuple(sum(a*b for a,b in zip(v,col)) for col in transpose(rows))


def multiply(a,b):
    return [combine(row,b) for row in a]


def identity(n):
    return [tuple(int(i==j) for j in range(n)) for i in range(n)]


def eliminate(M):
    """Exact determinant and inverse, or zero and None."""
    n=len(M)
    A=[list(map(F,r))+list(map(F,t)) for r,t in zip(M,identity(n))]
    d=F(1)
    for k in range(n):
        i=next((i for i in range(k,n) if A[i][k]),None)
        if i is None:
            return 0,None
        if i!=k:
            A[k],A[i]=A[i],A[k]
            d=-d
        p=A[k][k]
        d*=p
        A[k]=[x/p for x in A[k]]
        for i in range(n):
            if i!=k and A[i][k]:
                A[i]=[x-A[i][k]*y for x,y in zip(A[i],A[k])]
    return d,[tuple(r[n:]) for r in A]


def tex_rows(tex,tag):
    block=tex.split(r'\label{eq:'+tag+'}')[1].split(r'\end{array}',1)[0]
    block=block.split(r'\begin{array}',1)[1].split('\n',1)[1]
    block=re.sub(r'\s+','',block.replace(r'\hline','').replace(r'\bar','-'))
    return [s.rstrip('.').split('&')[1:] for s in block.split(r'\\') if '&' in s]


def displayed_characters(tex):
    """One factor per Galois orbit. Coordinates in each are in the power basis."""
    def rat(row):
        return ('Q',list(zip(row)))
    def quad(d,u,v,den=1):
        return (d,[(F(a,den),F(b,den)) for a,b in zip(u,v)])

    a,b,c,g,h,k,u,v=[list(map(int,r)) for r in tex_rows(tex,'cspair')]
    yield 'B27',[('cubic',list(zip(a,b,c))),rat(g),rat(h),rat(k),quad(-7,u,v,2)]

    for key,start,J in [('Q16R',8,(1,2,3)),('Q10R',0,(2,3,4))]:
        rows=tex_rows(tex,'pumid13')[1:7]
        a,b,A,B,h,x=[list(map(int,r[start:start+8])) for r in rows]
        triples=[rat([x[i]+3*(i==p)-(i in J) for i in I]) for p in J]
        yield key,[quad(13,a,b),rat(A),rat(B),rat(h),*triples]

    rows=tex_rows(tex,'silverfiveframes')[1:]
    for key,col,second in [('S1',0,False),('S3',1,True),('S5',2,True),('S4',2,False)]:
        def field(i):
            return list(map(int,rows[i][col].split(',')))
        a,b,L,Z,u,v,t,c=([init]+field(i) for init,i in
            zip((1,0,2,0,2 if col==2 else 1,0 if col==2 else 1,1,0),
                (0,1,2,3,4,5,8 if second else 6,9 if second else 7)))
        tail=[quad(-7,u,v,2)] if col==2 else [rat(u),rat(v)]
        yield key,[quad(2,a,b),quad(2,t,c),quad(-7,L,Z,2),*tail]

    _,d,a,b=tex_rows(tex,'q17chars')
    # z=18+5 sqrt(13). Use the plus sign at A_1 and X before X^*.
    def expand(x):
        if x=='2z':
            return 36,10
        k,_,l=x.replace('r_0','').partition('+')
        return int(k),int(l or '0')
    t,v=transpose([expand(x) for x in d])
    M=[(1,0,0,1),(0,0,0,0),(1,1,1,0),(1,-1,-1,0),
       (0,1,-1,-1),(0,-1,1,-1),(-1,0,0,1),(0,0,0,0)]
    yield 'Q17N',[quad(13,t,v,2),rat(list(map(int,a))),rat(list(map(int,b))),('M2',M)]


def component(kind,x,y):
    if kind=='Q':
        return (x[0]*y[0],)
    if kind=='M2':
        return tuple(x[2*i]*y[j]+x[2*i+1]*y[2+j] for i,j in product(range(2),repeat=2))
    if kind=='cubic':
        # r^3 = 1+2r-r^2.
        p=[0]*5
        for i,j in product(range(3),repeat=2):
            p[i+j]+=x[i]*y[j]
        for k in (4,3):
            p[k-3]+=p[k]
            p[k-2]+=2*p[k]
            p[k-1]-=p[k]
        return tuple(p[:3])
    return x[0]*y[0]+kind*x[1]*y[1],x[1]*y[0]+x[0]*y[1]


def reconstruct(reps):
    X=[tuple(x for _,g in reps for x in g[i]) for i in I]
    require(all(len(v)==8 for v in X),'eight coordinates')
    d,P=eliminate(X)
    require(d,'representations must separate')
    def row(i,j):
        p=tuple(x for k,f in reps for x in component(k,f[i],f[j]))
        v=combine(p,P)
        require(all(t>=0 and t.denominator==1 for t in v),'integrality')
        return list(map(int,v))
    return [[row(i,j) for j in I] for i in I]


# Coefficients of w as (label, coefficient) and the residue in the paper.
GEN={'B27':([(5,1),(7,-2)],7),'Q16R':([(1,1),(2,-2)],2),
     'Q10R':([(1,2),(2,1),(3,-1)],2),'S1':([(4,1),(6,-1)],10),
     'S3':([(1,1),(3,-1)],8),'S5':([(2,1),(5,-1)],5),
     'S4':([(2,1),(5,1),(7,-1)],3)}


def generators(name,N):
    if name=='Q17N':
        spec=[[(2,1)],[(3,1)]]
        words=['','a','b','aa','ab','ba','aaa','aba']
        expected=5
    else:
        gen,expected=GEN[name]
        spec=[gen]
        words=['a'*i for i in I]
    matrices=[[[sum(w*N[i][j][k] for j,w in g) for k in I] for i in I] for g in spec]
    R=[]
    for word in words:
        v=identity(8)[0]
        for letter in word:
            v=combine(v,matrices['ab'.index(letter)])
        R.append(v)
    det,_=eliminate(R)
    require(det.denominator==1 and det%13==expected,name+' generating words')
    return matrices,int(det)%13


def match(tex,records):
    answers={}
    for key,reps in displayed_characters(tex):
        N=reconstruct(reps)
        answers[key]=N
        M,det=generators(key,records[key]['N'])
        require(generators(key,N)==(M,det),key+' right multiplication')
        for i,j,k in product(I,repeat=3):
            require(N[i][j][k]==records[key]['N'][i][j][k],(key,i,j,k))
        print(key,'generators',len(M),'det mod 13',det,'ordered coefficients 512 PASS')
    require(len(answers)==8 and answers.keys()==records.keys(),'eight based rings')
    require(answers['Q17N'][2][3][4]==1 and answers['Q17N'][3][2][4]==2,
            'matrix orientation')
    print('All 4096 ordered fusion coefficients agree in the indicated bases.')
    return answers


if __name__=='__main__':
    source=Path(sys.argv[1]) if len(sys.argv)>1 else PAPER
    data=Path(sys.argv[2]) if len(sys.argv)>2 else DATA
    match(source.read_text(encoding='utf8'),json.loads((data/'fusion.json').read_text()))
