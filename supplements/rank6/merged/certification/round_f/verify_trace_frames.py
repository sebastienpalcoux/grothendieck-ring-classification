"""Check the trace-form identity from the integer tensors, in the power basis of D."""
import argparse,itertools,json
from pathlib import Path
from sympy import Matrix,Poly,eye,zeros,symbols,Rational,invert,prod
x=symbols('x')
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--registry',type=Path,default=Path(__file__).resolve().parents[2]/'census/rank6_models.json')
args=parser.parse_args()
if not __debug__:raise SystemExit("Run with assertions enabled.")
rings=json.loads(args.registry.read_text())['rings']
counts={}; full=[]; omitted=[]
for row in rings:
 A=[Matrix(a) for a in row['N']];C=sum((a*a.T for a in A),zeros(6))
 factors=Poly(C.charpoly(x).as_expr(),x).factor_list()[1]
 P,m=max(factors,key=lambda pair:pair[0].intervals(eps=Rational(1,100000))[ -1 ][0][0])
 k=P.degree()
 if k not in [3,4,6]:continue
 name=row['atlas_id'] or row['model_tex']
 if m!=1:omitted.append(name);assert name=="R6_1_23" and m==2
 assert all(a*b==b*a for a,b in itertools.combinations(A,2))
 p=P.as_expr(); q=prod(h.as_expr() for h,j in factors if h!=P)
 project=Poly((q*invert(q,p,x)).expand(),x)
 def eval_pol(poly,M):
  a=zeros(M.rows)
  for c in poly.all_coeffs():a=a*M+c*eye(M.rows)
  return a
 E=eval_pol(project,C)
 if m==2:
  [g]=[a for a in A[1:] if a*a==eye(6)]
  E=E*(eye(6)+g)/2
 assert E*E==E and E.trace()==k
 K=zeros(k)
 for j in range(k-1):K[j+1,j]=1
 for j in range(k):K[j,k-1]=-P.nth(j)
 trace=lambda n:(K**n).trace()
 T=Matrix(k,k,lambda i,j:trace(i+j)); G=Matrix(k,k,lambda i,j:trace(i+j-1))
 Y=T.inv()*Matrix(k,6,lambda i,j:((C**i)*E*A[j]).trace())
 assert Y*Y.T==G.inv() and (Y*Y.T).det()==K.det()/P.discriminant()
 assert sum((Y[:,j].T*G*Y[:,j])[0] for j in range(6))==k
 assert all(0<(Y[:,j].T*G*Y[:,j])[0]<=1 for j in range(6))
 counts[k]=counts.get(k,0)+1
 if k==6:
  sub=[]
  for k0 in range(2,6):
   for J in itertools.combinations(range(1,6),k0-1):
    S=set((0,)+J)
    if all(all(i0 in S or A[i][j,i0]==0 for i0 in range(6)) for i in S for j in S):sub.append(k0)
  full.append((name,K.det(),sub))
assert sorted(x[1] for x in full)==[5**3*7**4,13**5]
assert sorted(x[2] for x in full)==[[],[2,3]]
print('Perron components in degrees 3, 4 and 6:',counts)
print('Repeated factors separated by the order-two invertible:',omitted)
print('Full-degree rings, exact norms and ranks of proper fusion subrings:',full)
