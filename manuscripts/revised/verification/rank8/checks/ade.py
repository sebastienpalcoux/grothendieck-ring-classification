"""Pointed rank-eight presentations from positive Hecke sources.

The oriented matchings and the two phase conventions are those of
H. He, Morita equivalence for Fibonacci Hecke categories of finite ADE type,
Tables 2, 3 and the appendix. Module existence and lift equivalence are
mathematical inputs. This file checks the decategorified calculations.
"""
from collections import Counter, defaultdict
from pathlib import Path
from functools import lru_cache
from itertools import combinations
import json
from math import isqrt
from golden import degree,norm
from model_rules import eye,mm,fib,D2,tensor,hecke_extension,h4

BASE=Path(__file__).resolve().parent.parent
TARGET=BASE/'ade-models.json'
SOURCE={
    'A1^3':(0,2,4),
    'A2+A1':(0,1,3),
    'A3':(0,1,2)
}
# Source, graph name, target ring, vertex heights, matching edges, phase exponents.
ROWS=[
 ('A1^3','2',37,'01','01 01 01',[-36,36]),
 ('A1^3','4a',37,'0112','0213 0123 0123',[0]),
 ('A1^3','4b',37,'0112','0123 0213 0123',[0]),
 ('A1^3','4c',37,'0112','0123 0123 0213',[0]),
 ('A1^3','8',37,'01121223','02134657 01234567 04152637',[0]),
 ('A2+A1','8',67,'01011212','01234567 03124756 04152637',[0]),
 ('A3','4',96,'0101','0123 0312 0123',[-40,40]),
 ('A3','8a',129,'01122334','01234567 01243657 02134657',[0]),
 ('A3','8b',129,'01122334','01234567 02143567 02134657',[0]),
]

@lru_cache(None)
def hecke(t):
    # Permutations act on the left. Keep one shortest word for every element.
    edges=SOURCE[t]
    n=edges[-1]+2
    def left(w,j):
        i=edges[j]
        return tuple(2*i+1-a if a in (i,i+1) else a for a in w)
    group=[tuple(range(n))]
    rank={group[0]:0}
    words=['']
    for v,w in enumerate(group):
        for j in range(3):
            a=left(w,j)
            if a not in rank:
                rank[a]=len(group)
                group.append(a)
                words.append(str(j+1)+words[v])
    k=len(group)
    assert k=={'A1^3':8,'A2+A1':12,'A3':24}[t]
    G=[]
    for j in range(3):
        a=[[0]*k for i in range(k)]
        for i,w in enumerate(group):
            y=rank[left(w,j)]
            a[i][y]=1
            if len(words[y])<len(words[i]):a[i][i]=1
        G.append(a)
    R=actions(words,G)
    return words,R

def actions(words,G):
    n=len(G[0])
    V={'':eye(n)}
    for w in words[1:]:
        # Row coordinates. The rightmost letter acts first.
        v=eye(n)
        for s in w[::-1]:
            v=mm(v,G[int(s)-1])
        V[w]=v
    return [V[w] for w in words]

def graph(t,H,S):
    height=list(map(int,H))
    n=len(H)
    Y=[]
    for pairs in S.split():
        assert sorted(map(int,pairs))==list(range(n))
        g=[[0]*n for a in range(n)]
        for a,b in zip(map(int,pairs[::2]),map(int,pairs[1::2])):
            assert abs(height[a]-height[b])==1
            g[a][b]=g[b][a]=1
            v=max([a,b],key=lambda u:height[u])
            g[v][v]=1
        assert mm(g,g)==[[v+int(a==b) for b,v in enumerate(row)]
                           for a,row in enumerate(g)]
        Y.append(g)
    for i,j in combinations(range(3),2):
        a,b=Y[i],Y[j]
        if SOURCE[t][j]-SOURCE[t][i]==1:
            assert mm(mm(a,b),a)==mm(mm(b,a),b)
        else:
            assert mm(a,b)==mm(b,a)
    return Y

def pointed(P,m):
    order=[m]
    for v in order:
        for g in P:
            u,=[j for j,b in enumerate(g[v]) if b and j!=v]
            if u not in order:order.append(u)
    assert len(order)==len(P[0])
    return [[[g[i][j] for j in order] for i in order] for g in P]

def recover(t,B):
    # Only the based source and the underlying object are used here.
    W,R=hecke(t)
    G=[R[W.index(s)] for s in '123']
    star=[x.index(1) for x in [[u[0] for u in v] for v in R]]
    gram=[[sum(a*b for a,b in zip(R[star[i]][j],B))
           for j in range(len(W))] for i in range(len(W))]
    def pair(x,y):
        return sum(a*b*w for a,u in zip(x,gram) if a for b,w in zip(y,u) if b)
    S=[eye(len(W))[0]]
    A=[[] for a in G]
    for v in S:
        for M,U in zip(G,A):
            y=mm([v],M)[0]
            h=pair(v,y)
            assert h in (0,1)
            z=[a-h*b for a,b in zip(y,v)]
            assert pair(z,z)==1
            match=[i for i,x in enumerate(S) if pair(x,z)]
            if not match:
                assert len(S)<8
                match=[len(S)]
                S.append(z)
            assert len(match)==1 and pair(S[match[0]],z)==1
            U.append([pair(y,x) for x in S])
    return [[r+[0]*(len(S)-len(r)) for r in u] for u in A]

def dimension_test(L):
    # Coefficients are in ascending degree. Determine d,k by norm and trace.
    all5=defaultdict(set)
    for r in L:
        if r['degree']!=2:continue
        n,tr,a=r['minimal_polynomial']
        delta=tr*tr-4*n
        if 5*isqrt(delta//5)**2!=delta:continue
        assert n>0 and a==1
        for d in range(1,7):
            k=isqrt(n//(5 if d%2 else 1))
            x,y=degree(d,k)
            if norm((x,y))==n and 2*x+y==-tr:
                all5[d].add(k)
                break
        else:raise AssertionError(r['key'])
    assert dict(all5)=={1:{4,6,10,12},2:{10},3:{5,8,15,20,24},4:{20,45},6:{60}}

def output():
    targets={37:('Fib3',tensor(tensor(fib,fib),fib)),
             67:('Fib2D2',tensor(fib,D2)),
             96:('H4',h4()),129:('H8',hecke_extension(5,7))}
    R0=json.loads((BASE/'rank8-rings.json').read_text())
    rings=R0['realized']
    dimension_test(rings+R0['unresolved'])
    for num,(key,N) in targets.items():
        assert rings[num-1]['key']==key and rings[num-1]['N']==N
    seen={}
    byring=Counter()
    result=[]
    for t,name,num,H,S,ph in ROWS:
        words,R=hecke(t)
        G=graph(t,H,S)
        V=actions(words,G)
        roots=defaultdict(list)
        for v in range(len(H)):
            B=tuple(M[v][v] for M in V)
            assert recover(t,B)==pointed(G,v)
            roots[B].append(v)
        for B,vertices in roots.items():
            assert (t,B) not in seen
            seen[t,B]=num
            byring[num]+=len(ph)
            result.append(dict(source=t,graph=name,ring_number=num,
                ring_key=targets[num][0],heights=list(map(int,H)),
                matching_edges=[[[int(i),int(j)] for i,j in zip(p[::2],p[1::2])]
                                for p in S.split()],root_orbit=vertices,
                phase_exponents=ph,
                internal_end={w or 'e':b for w,b in zip(words,B) if b}))
    assert Counter(seen.values())=={37:22,67:4,96:2,129:16}
    assert byring=={37:24,67:4,96:4,129:16}
    return dict(title='Rank-eight Morita duals of positive Fibonacci Hecke categories',
        source_convention='Fixed labelled sources. Colours 1,2,3 in order. The edge of A2+A1 is 12.',
        graph_convention='Vertices start at 0. Each matching exchanges its endpoints and adds a loop at the higher one.',
        phase_convention='Each entry d specifies one multiplication by the normalized module construction of H. He, Tables 2, 3 and appendix. The face character is exp(2 pi i d/120).',
        algebra_convention='One record per underlying object. Reduced words name source simples. e denotes the tensor unit. Coefficients are multiplicities in the internal end at any listed root.',
        product='Use the internal composition of the specified module. The multiplication matrices of the algebras are not tabulated. Dual fusion tensors are indexed by ring_number in rank8-rings.json.',
        underlying_objects=len(result),algebra_classes=sum(byring.values()),objects=result)

def run():
    o=output()
    assert o==json.loads(TARGET.read_text())
    print('ADE, fixed sources. Dual numbers, objects and algebra classes')
    for n in (37,67,96,129):
        L=[x for x in o['objects'] if x['ring_number']==n]
        print(n,len(L),sum(len(x['phase_exponents']) for x in L))

if __name__=='__main__':
    run()
