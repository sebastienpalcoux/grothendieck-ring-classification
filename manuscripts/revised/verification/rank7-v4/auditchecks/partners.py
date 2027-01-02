"""Check three external proof interfaces using only the data and the printed formulas.
Also test the constructions from SU(2), the type-D quotient and SU(3).
"""
from inventory import catalogue,I,E,AX,BASE,mult,left
from groups import match
from number import dimensions,character_check,qfield,char,pprod,pmul,solve
from fractions import Fraction as F
from itertools import product,permutations
from math import prod
import re,json

TO=BASE/'companions'
def goal(i):return catalogue[i-1]['N']
def center():
    c=json.loads((TO/'morita'/'modular_datum.json').read_text())
    z=[j for j,v in enumerate(c['twist_exponents']) if v%60==0]
    assert z==[0,1,2,3,4,9,10]
    R=qfield(5)
    s=[]
    for i in z:
        a,b,h=c['entry_key'][c['lower_triangle'][i][0]]
        assert h==0
        s.append((a+F(b,2),F(b,2)))
    assert s==[(9,-4),(9,4),(15,0),(12,0),(3,0),(6,-2),(6,2)]
    assert R.add(*s)==R.const(60)
    f=[R.scale(R.inv(q),60) for q in s]
    assert f==[(540,240),(540,-240),(4,0),(5,0),(20,0),(F(45,2),F(15,2)),(F(45,2),F(-15,2))]
    N=goal(30)
    Z=left(N,[sum(N[i][i][j] for i in I) for j in I])
    assert all(N[i][i][0]==1 for i in I)
    assert char(Z)==pprod(R.minimal(t) for t in f if t[1]>=0)
    print('Hecke vacuum row over twist one, 60 S:',s)
    print('Row 30 reciprocals checked as the seven eigenvalues, one D, rational 4,5,20.')
def nc():
    A=json.loads((TO/'noncommutative'/'fusion_rings.json').read_text())
    N=A[2]['multiplication']
    assert N==json.loads((TO/'morita'/'candidate.json').read_text())
    text=(TO/'noncommutative'/'appendix-a.tex').read_text()
    app=text.split('% BEGIN EXCEPTIONAL FUSION MATRICES')[1].split('% END EXCEPTIONAL FUSION MATRICES')[0]
    matrices=re.findall(r'N_(\d)=\\begin\{pmatrix\}(.*?)\\end\{pmatrix\}',app,re.S)
    assert len(matrices)==6
    for k,v in matrices:
        assert [[int(x) for x in row.split('&')] for row in v.split('\\\\')]==N[int(k)]
    p=(0,6,1,2,5,3,4)
    assert [[[N[i][j][k] for k in p] for j in p] for i in p]==goal(33)
    for j,t in zip((14,20),A[:2]):
        u=match(t['multiplication'],goal(j))
        assert u
        print('NC',j,'catalogue -> companion',u)
    print('NC 33 in Appendix A and two data files, catalogue -> companion',p)
def spider():
    N=goal(31)
    star=[0,2,1,4,3,5,6]
    H,d=dimensions(31)
    e=tuple((a,-b) for a,b in d)
    R=qfield(-7)
    z=R.const(0)
    x=R.one
    y=R.const(-1)
    o=(F(-1,2),F(1,2))
    oc=(F(-1,2),F(-1,2))
    S=[[x,x,x,z,z,z,y],[x,o,oc,x,x,z,z],[x,oc,o,x,x,z,z],
        [x,z,z,o,oc,y,x],[x,z,z,oc,o,y,x]]
    # Check all columns against every character, independent of spider.py.
    assert character_check(H,N,d)==(560,392) and character_check(H,N,e)==(560,-392)
    for u,f in zip(S,[4,7,7,7,7]):
        character_check(R,N,u)
        assert R.add(*(R.mul(u[j],u[star[j]]) for j in I))==R.const(f)
        assert z in u
    assert [max(map(max,Q)) for Q in N]==[1,5,5,2,2,8,10] and N[6][6]==[1,5,5,2,2,8,10]
    graph=[list(map(int,s)) for s in ('0001000','0100011','0010011','0000110','1000001','0110112','0111022')]
    assert graph==[N[i][3] for i in I]
    P=[[a+b for a,b in zip(x,m)] for x,m in zip(E,graph)]
    P6=E
    for j in range(6):P6=mult(P6,P)
    assert all(min(v)>0 for v in P6)
    assert all(graph[i][i]>0 for i in (1,2,5,6))
    print('All seven printed spider characters on 49 products. Row 31 order unchanged, graph and T square OK.')
def su2():
    for k in (6,12,13):
        u=list(range(k+1))
        V=[[int(abs(i-j)==1) for i in u] for j in u]
        W=[[[int(i==j) for j in u] for i in u],V]
        for _ in range(2,k+1):
            T=[[sum(x*y for x,y in zip(v,w))-t for w,t in zip(V,a)]
               for v,a in zip(W[-1],W[-2])]
            W.append(T)
        if k==6:
            assert W==goal(8)
            U=[[v[::-1] if a%2 and b%2 else v for b,v in enumerate(M)] for a,M in enumerate(W)]
            assert U==goal(9)
        else:
            assert [[[W[2*i][2*j][2*h] for h in I] for j in I] for i in I]==goal(k)
    def D(i,j):
        if j<i:return D(j,i)
        if j<5:return [h for r in range(j-i,i+j+1) for h in ([5,6] if r==5 else [min(r,10-r)])]
        if i<5:return list(range(5-i,5))+[j if not i%2 else 11-j]
        return [0,2,4] if i!=j else [1,3,11-i]
    N=[[[D(i,j).count(k) for k in I] for j in I] for i in I]
    p=match(N,goal(23))
    assert p
    print('Level 6 recursion, twist, levels 12,13. Row 23 catalogue -> type D',p)
def su3():
    # Kac-Peterson ratios at level five. Use Z[z]/(z^4+1), z=e^(2 pi i/8);
    # clear the Weyl denominators throughout. Triality zero removes thirds.
    W=[(a+b,b,0) for a in range(6) for b in range(6-a) if not (a-b)%3]
    rho=(2,1,0)
    perms=[(p,(-1)**sum(p[j]<p[i] for j in range(3) for i in range(j))) for p in permutations(range(3))]
    def numerator(t,u):
        v=[0]*4
        for p,e in perms:
            r=(sum((t[i]+rho[i])*(u[j]+rho[j]) for i,j in enumerate(p))-
               sum(t)*(sum(u)+3)//3)%8
            v[r%4]+=e*(1 if r<4 else -1)
        return tuple(v)
    def times(a,b):
        v=pmul(a,b)
        return tuple(x-y for x,y in zip(v[:4],v[4:]+(0,)))
    T=[[numerator(t,u) for t in W] for u in W]
    assert len(T)==7 and all(any(v[0]) for v in T)
    A=[list(r) for M in T for r in zip(*(times(x,M[0]) for x in M))]
    def rule(i,j):
        b=[x for M in T for x in times(M[i],M[j])]
        w=solve(A,b)
        assert w!=None and all(x>=0 and not x%1 for x in w)
        return list(map(int,w))
    N=[[rule(i,j) for j in I] for i in I]
    p=match(N,goal(21))
    assert p
    print('Row 21, Weyl determinant ratios over cyclotomic 8, catalogue to weights',
          [(W[i][0]-W[i][1],W[i][1]) for i in p])
if __name__=='__main__':
    center();nc();spider();su2();su3()
