"""Inductions in the common center from Figures 2, 5, 6 alone.

Read the companion's printed graph data. Calculate R_8 and R_7 on the
eight odd simples of Figure 2, and M^(8), M^(7) in the two other pairs.
Test the two Gram factorizations, both pairs of internal ends and the
character values used in Section 210. No connection or census is read.
"""
from pathlib import Path
from itertools import product
import re
import sys
from match_subfactors import (require, DATA, PAPER, combine, multiply, transpose,
                              identity, eliminate, displayed_characters, tex_rows)


def plus(v,w,sign=1):
    return tuple(a+sign*b for a,b in zip(v,w))


def dot(v,w):
    return sum(a*b for a,b in zip(v,w))


def mat(rows):
    return [tuple(row.count(str(j)) for j in range(1+max(map(int,''.join(rows))))) for row in rows]


def gram(a):
    return multiply(a,transpose(a))


def paired(u,X):
    return [dot(u,x) for x in transpose(X)]


def main(tex,sf):
    H,G=map(mat,tex_rows(sf,'q4graphs')[1:3])
    require(len(H)==8 and len(G)==12 and len(G[0])==8,'H and G')
    det,Q=eliminate(gram(transpose(G)))
    require(det==324,'det Gram(G)')
    inverse=multiply(Q,transpose(G))
    tau=(0,1,2,4,3,5,6,7,8,9,11,10)
    S=gram([G[j] for j in tau])
    action,mults={},{}
    for a,label in ((8,'q10r'),(7,'q17n')):
        B,D=[mat(sf.split('{figures/'+label+'-'+side+'}}',1)[1].split(r'\ttfamily ',1)[1].split('}',1)[0].split())
             for side in ('principal','dual')]
        require(len(B)==12 and len(D)==8 and len(B[0])==len(D[0])==6,'shadings')
        star=range(8) if a==8 else (0,1,2,3,5,4,6,7)
        mults[a]=multiply(B,transpose([D[i] for i in star]))
        Y=multiply(gram(B),G)
        R=multiply(inverse,Y)
        require(multiply(G,R)==Y and transpose(R)==R,'R intertwining and duality')
        require(all(t>=0 and t.denominator==1 for row in R for t in row),'odd action')
        action[a]=[tuple(map(int,row)) for row in R]
        print('C_'+str(a),'eight-vertex action and two-step restrictions PASS')
    T=[(1,0,0,0,0,0),(0,1,1,0,0,0),(1,1,1,0,0,0),(0,1,0,1,1,0),
       (0,0,0,1,0,0),(1,2,1,1,1,1),(0,2,1,0,1,2),(0,1,0,0,1,0)]
    # Compare the displayed T as well.
    printed=tex.split('Let $T$ give the multiplicities',1)[1].split(r'\begin{pmatrix}',1)[1].split(r'\end{pmatrix}',1)[0]
    require(T==[tuple(map(int,row.split('&'))) for row in printed.strip().split(r'\\')],'printed T')
    u=(0,-1,1,0,1,0)
    require(gram(T)==action[8] and all(dot(row,u)==0 for row in T),'first free Gram')
    require(eliminate(gram([T[i] for i in (0,1,3,4,5)]))[0]!=0,'rank five')
    R=action[7]
    p,q=R[0],R[4]
    a=(0,1,0,0,0,0,0,1)
    b=(0,0,1,1,0,2,2,0)
    require(R==gram(transpose([p,q,plus(a,b),plus(a,b),b])),'second free Gram')
    require(p[0]==q[4]==1 and p[4]==q[0]==0,'two different units')
    print('Six and five simple modules on the other odd side PASS')
    left,right={},{}
    for j in (8,7):
        left[j]=[dot(row,action[j][0]) for row in H]
        right[j]=list(plus(mults[j][0],mults[j][2]))
    require(left[8]==[1,1,1,1,0,1,2,1] and right[8]==[1,1,2,1,1,0,1,1],'Q2 internal ends')
    require(left[7]==[1,1,0,0,0,2,2,3] and right[7]==[1,1,1,1,1,1,3,2],'Q17 internal ends')
    print('Internal ends',left[8],right[8],left[7],right[7],'PASS')

    # g=U_1, X=U_2. Right multiplication by 1+X is S.
    I=identity(12)
    require(S[0]==plus(I[0],I[2]) and S[1]==plus(I[1],I[4]),'X and gX')
    y=plus(I[0],I[1])
    k=plus(plus(I[2],I[3]),y,-1)
    require(combine(k,G)==plus(identity(8)[1],identity(8)[7]),'odd sum')
    # (1+g)(X-1)(X+1)(X-1) in the rank-twelve ring.
    z=combine(plus(combine(y,S),y,-2),S)
    w=plus(combine(z,S),z,-2)
    require(w==(1,1,1,0,1,0,4,4,2,2,2,2),'before 1+g')
    # The permutation on the last six coordinates is immaterial.
    W=plus(w,[w[i] for i in (1,0,3,2,5,4,6,7,8,9,10,11)])
    require(W==(2,2,1,1,1,1,8,8,4,4,4,4),'odd product')
    require(paired(W,mults[8])[1:3]==[66,102],'quadratic forms')
    print('Odd sum, product and quadratic forms 66 and 102 PASS')

    chars=dict(displayed_characters(tex))
    def values(key,v):
        return [combine(v,rows) for kind,rows in chars[key]]
    for name,end,tail in [('Q16R',left[8],(3,0,0,0)),('Q10R',right[8],(0,3,0,0))]:
        require(values(name,end)==[(87,24),(1,),(9,)]+[(z,) for z in tail],
                name+' induction values')
    require(values('Q16R',left[7])[3:]==[(0,),(3,),(0,),(0,)],'Q4 scalar position')
    require(values('Q17N',right[7])[1:3]==[(0,),(3,)],'two nine-labels')
    print('Scalar positions for all three inductions PASS')


if __name__=='__main__':
    source=Path(sys.argv[1]) if len(sys.argv)>1 else PAPER
    data=Path(sys.argv[2]) if len(sys.argv)>2 else DATA
    main(source.read_text(encoding='utf8'),(data.parent/'Seven_subfactors.tex').read_text(encoding='utf8'))
