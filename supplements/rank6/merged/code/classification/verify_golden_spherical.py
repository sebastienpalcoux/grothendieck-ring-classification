"""Unequal spherical and Perron pairs in the golden field, above FP dimension 1650."""
from fractions import Fraction as F
from math import isqrt

# Elements a + b sqrt(5), with exact signs and order.
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def mul(x,y):return (x[0]*y[0]+5*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def conjugate(x):return (x[0],-x[1])
def norm(x):return mul(x,conjugate(x))[0]
def inverse(x):return tuple(t/norm(x) for t in conjugate(x))
def pos(x):
    a,b=x
    if a>=0 and b>=0:return bool(a or b)
    if a<=0 and b<=0:return False
    return (a*a-5*b*b)*a>0
def diff(x,y):return (x[0]-y[0],x[1]-y[1])
def rational(n):return (F(n),F(0))
one=rational(1)
u=(F(3,2),F(1,2))
eligible=[]
for k in range(1,9):  # y-x<18 and k sqrt(5)=y-x
 for t in range(1,20):
    alpha=(F(t,2),-F(k,2)); beta=conjugate(alpha); m=norm(alpha)
    if (t-k)%2 or not pos(alpha) or not pos(diff(one,alpha)) or not pos(diff(rational(18),beta)):continue
    if m.denominator!=1 or t*t%m:continue
    for a in range(3,61):
     for b in range(a,61):
        if a==b==3 or (a!=b and isqrt(int(a*b*m))**2!=a*b*m):continue
        s=rational(1-F(1,a)-F(1,b))
        p=rational(F(1,1650))
        h=add(one,inverse(alpha)); hconj=conjugate(h)
        pp=mul(diff(s,mul(h,p)),inverse(hconj))
        d1=diff(pp,p);d2=diff(mul(pp,inverse(beta)),mul(p,inverse(alpha)))
        assert pos(d1) and pos(d2)
        if pos(diff(add(mul(d1,d1),mul(d2,d2)),rational(F(1,5)))):continue
        eligible.append((a,b,t,k))
assert eligible==[(4,4,3,1),(4,4,6,2),(4,4,7,3)]
A=add(rational(2),u);B=conjugate(A);r=inverse(mul(u,u))
c=diff(rational(0),add(A,B))
for z in [diff(mul(A,A),mul(B,B)),diff(one,r),diff(mul(r,mul(A,A)),mul(B,B))]:c=mul(c,z)
assert norm(c)==-2701125
z=one;n=0
while True:
    n+=1;z=mul(z,u);D=add(A,mul(B,z))
    if norm(D)>abs(norm(c)):break
    if pos(diff(D,rational(1650))):assert norm(c)%norm(D)!=0
print('Three ratio/denominator cases; the norm-four ratio has no admissible height.')
