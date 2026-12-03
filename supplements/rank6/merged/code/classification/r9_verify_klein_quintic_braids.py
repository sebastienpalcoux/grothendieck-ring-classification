"""Verify the odd-generator braid reconstruction over the exact field Q(zeta_24).
The companion rank-26 data and cubic-braid verifier can be placed beside this file
or below source/classification. Requires SymPy.
"""
from contextlib import redirect_stdout
from io import StringIO
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
import runpy

search = (Path(__file__).resolve().parent, Path.cwd() / "source/classification",
          Path(__file__).resolve().parent / "source/classification")
companion = next(directory / "verify_klein_cubic_braids.py" for directory in search
                 if (directory / "verify_klein_cubic_braids.py").is_file())
with redirect_stdout(StringIO()):
    helpers = runpy.run_path(str(companion))
K, z, zero, one, tw, N, S, d, mat, trace, DomainMatrix, DDM = (
    helpers[name] for name in ("K", "z", "zero", "one", "tw", "N", "S", "d",
                                "mat", "trace", "DomainMatrix", "DDM"))

def certificate(e, full):
    if len(e) < 4:
        return helpers["certificate"](e, full)[:2]
    a, b, c, v = [z**k for k in e]
    exponent = e[1] + e[2] - e[0] - e[3]
    assert exponent % 2 == 0
    for sign in (1, -1):
        h = sign*z**((exponent//2)%24)
        u = one + one/h + one/h**2
        A = mat([[a, u*b, u*c, v], [0,b,(one+one/h)*c,v], [0,0,c,v],[0,0,0,v]])
        B = mat([[v,0,0,0],[-c,c,0,0],[h*b,-(h+1)*b,b,0],
                 [-h**3*a,(h**3+h**2+h)*a,-(h**2+h+1)*a,a]])
        assert A*B*A == B*A*B
        if (A*B)**3 == I(4)*z**full:
            return A,B
    raise AssertionError("No four-dimensional block with this full twist")

def six(es):
 X=[z**e for e in es];a,b,c,d,v=X;D=[prod(X[j]-u for j in range(5) if j!=i) for i,u in enumerate(X)]
 e=lambda n,X:sum((prod(sub) for sub in combinations(X,n)),zero)
 p=[prod(X)-u**3*v**2 for u in X]
 q=[0]+[a*X[i]+prod(X[j] for j in (1,2,3) if i!=j) for i in (1,2,3)]
 G=[[zero]*6 for i in range(6)]
 for i,u in enumerate(X[:4]):
  T=X[:i]+X[i+1:]
  G[i][i]=(e(4,T)*e(1,T)-u*v*e(3,T))/D[i]
 for i,j,k in permutations((1,2,3)):
  G[0][i]=p[i]*q[j]*q[k]/(a**2*D[i])
  G[i][0]=p[0]/(X[i]**2*D[0])
  G[i][j]=q[i]*p[j]/(X[i]**2*D[j])
 Ds=mat([[X[i] if i==j else zero for j in range(4)] for i in range(4)])
 F=mat([row[:4] for row in G[:4]])
 R=(Ds*F*Ds-F*Ds*F)*(one/v)
 cols=R.rref()[1]
 assert len(cols)==2
 U=R.extract(range(4),cols)
 rows=U.transpose().rref()[1]; J=U.extract(rows,(0,1)).inv()
 V=J*R.extract(rows,range(4))
 H=J*((Ds*U*v-F*Ds*U)*(one/v)).extract(rows,(0,1))
 G=F.hstack(U).vstack(V.hstack(H)).to_list()
 T=[[zero]*6 for i in range(6)]
 for i,u in enumerate(X+[v]): T[i][i]=u
 return mat(T),mat(G)
def I(n):
 return mat([[int(i==j) for j in range(n)] for i in range(n)])
def proj(T,e,v):
 out=I(T.shape[0])
 for j in set(e)-{v}:out=out*(T-I(T.shape[0])*z**j)*(one/(z**v-z**j))
 return out
parts={7:[(15,9,3),(9,)],20:[(15,3,18,0,9,9)],21:[(18,0),(18,0)],24:[(15,9,18,0)],25:[(3,9,18,0)]}
def block(matlist):
 out=matlist[0]
 for nxt in matlist[1:]:
  m,n=out.shape[0],nxt.shape[0]
  empty=lambda i,j:DomainMatrix.zeros((i,j),K).to_dense()
  out=out.hstack(empty(m,n)).vstack(empty(n,m).hstack(nxt))
 return out
ph=[15,9,3,9,18,0];chs=[2,3,5,6,17,19]
for k, e in zip(chs,ph):
 assert N[4][4][k]==1
 entry=sum((S[k][a]*S[1][b]*N[a][b][4]*z**((2*(tw[a]-tw[b])+tw[k]-tw[4])%24)
            for a,b in product(range(26),repeat=2) if N[a][b][4]),zero)
 assert entry==z**e
fixed={}
M={}
for y,ls in parts.items():
 phase=(tw[y]-3*tw[4])%24
 blocks=[]
 for E in ls:
  if len(E)==6:
   A,B=six(E[:-1])
  else:
   A,B=certificate(E,phase)
  assert A*B*A==B*A*B and (A*B)**3==I(len(E))*z**phase
  blocks.append((A,B))
 A,B=map(block,zip(*blocks)); C=A*B
 es=[v for E in ls for v in E]; assert sorted(es)==sorted(v for k,v in zip(chs,ph) for _ in range(N[k][4][y]))
 fixed[y]={v:proj(A,es,v) for v in set(es)}
 M[y]=A,B,C,C.inv()
total=lambda f,g:sum((d[y]*trace(f[y]*M[y][2]*g[y]*M[y][3]) for y in f.keys()&g.keys()),zero)
P={v:{y:H[v] for y,H in fixed.items() if v in H} for v in set(ph)}
for a,b in product(set(ph),repeat=2):
 da=sum((d[k] for k,v in zip(chs,ph) if v==a),zero)
 db=sum((d[k] for k,v in zip(chs,ph) if v==b),zero)
 assert total(P[a],P[b])==da*db/d[4]

def basis(y):
 P=fixed[y][9]
 C=P.extract(range(P.shape[0]),P.rref()[1]);rows=C.transpose().rref()[1]
 E=C.extract(rows,range(2)).inv()*P.extract(rows,range(P.shape[0]))
 assert C*E==P
 return [C*mat([[int((i,j)==(a,b)) for j in range(2)] for i in range(2)])*E for a,b in product(range(2),repeat=2)]
def addat(base,y,p):
 ret=base.copy();ret[y]=ret.get(y,p*zero)+p
 return ret
dirs=[]
base={y:fixed[y][9] for y in (24,25) if N[3][4][y]}
for y in (7,20):
 a,b,c,f=basis(y);base=addat(base,y,f)
 dirs.extend([{y:x} for x in (a-f,b,c)])
def rect(tab):
 return DomainMatrix.from_rep(DDM(tab,(len(tab),len(tab[0])),K))
rows=[]
for k,u in zip(chs,ph):
 if u==9:continue
 for rev in (True,False):
  trfun=lambda p:total(P[u],p) if rev else total(p,P[u])
  rows.append([trfun(x) for x in dirs]+[d[3]*d[k]/d[4]-trfun(base)])
G,piv=rect(rows).rref()
assert piv==(0,3,4)
expected=rect([[one,zero,zero,zero,zero,zero,one/2],
               [zero,zero,zero,one,zero,zero,one/2-(z**3+z**21)/4],
               [zero,zero,zero,zero,one,-2*one,z**6]])
assert G.extract(range(3),range(7))==expected

co=[one/2,one/2,one/2,G[1,6].element,z**6/2,-z**6/4]
named=base.copy()
for J,t in zip(dirs,co):
 for y,H in J.items():named=addat(named,y,H*t)
assert all(X*X==X and trace(X)==one for X in named.values())
other9={y:H-named.get(y,H*zero) for y,H in P[9].items()}
P3={a:(named if a==3 else other9 if a==6 else P[v]) for a,v in zip(chs,ph)}
for k,l in product(chs,repeat=2):
 assert total(P3[k],P3[l])==d[k]*d[l]/d[4]
for y in (0,1):
 yr=7
 A,B,_,_=M[yr]
 C=A*zero
 for i in (2,3,5,6):
  j=next(j for j in chs if N[i][j][y])
  C+=P3[i][7]*z**ph[chs.index(j)]
 assert A*C==C*A and C*B*C==B*C*B and (A*B*C)**4==I(4)*z**((tw[y]-4*tw[4])%24)
for y in (17,19):
 for yr in (24,25):
  A,B,_,_=M[yr]
  C=A*zero
  for i in chs:
   if i not in (17,19):
    par=[j for j in chs if N[i][j][y]]
    assert len(par)==1
    j=par[0]
   else:
    j=next(j for j in (17,19) if (2*(ph[chs.index(j)]+tw[yr])-tw[i]-tw[y])%24==0)
   C+=P3[i].get(yr,A*zero)*z**ph[chs.index(j)]
  assert A*C==C*A and C*B*C==B*C*B and (A*B*C)**4==I(4)*z**((tw[y]-4*tw[4])%24)

print("Odd-generator blocks, all 36 trace identities and four four-strand sectors verified.")
