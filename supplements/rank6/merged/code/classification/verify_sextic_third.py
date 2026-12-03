"""Exact supporting functionals for the sextic first, second and third moments."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
ZERO=(F(0),F(0)); ONE=(F(1),F(0)); Z=(F(0),F(1))
def plus(x,y):return (x[0]+y[0],x[1]+y[1])
def scale(a,x):return (a*x[0],a*x[1])
def mul(x,y):return (x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]+x[1]*y[1])
def norm(x):return x[0]**2+x[0]*x[1]+x[1]**2
powers=[ONE]
for i in range(6):powers.append(mul(powers[-1],Z))
assert powers[-1]==ONE
L2=[(F(1),F(1)),(-F(1,2),F(1)),(F(0),-F(1))]
L3=[(F(1),F(1)),(-F(1,3),F(1)),(F(0),F(1))]
def root_upper(x):
 n=10**7;s=isqrt((x*n*n).numerator//(x*n*n).denominator)
 return F(s+1,n)
def lower(l,m,h,delta):
 bound=(l+m+h)/6
 for k,f,mult in [(3,5,1),(2,7,2),(1,35,2)]:
  xi=powers[k];four=powers[(4*k)%6];D=[]
  for (a,b),(c,d) in product(L2,L3):
   v=plus(scale(l*a*c,ONE),scale(m*b*c,xi))
   v=plus(v,scale(h*a*d,powers[(-k)%6]))
   if delta:v=plus(v,mul(four,plus(scale(a*c,ONE),scale(-b*c,xi))))
   D.append(norm(v)/f)
  bound-=F(mult,6)*root_upper(max(D))
 return bound
first=lower(F(343,100),F(21,20),F(1),False)
second=lower(F(8),F(14,5),F(13,5),True)-F(13,5)*F(201,1000)
assert first>F(1904,10000) and second>F(801,10000)
# Bootstrap from the established D > 10^8 window.
t=F(1,10**8)
w=F(25,10**5)
assert 6*t < w*w
W_low=F(1901,10000)
W_high=F(202,1000)
assert first-F(343,100)*t-F(21,20)*w>W_low
for d, square, next_d in [(43,F(26,1000),1600),(1600,F(185,1000),4300)]:
 assert W_low-F(7,d)>square and square/t>next_d**2
assert W_low-F(7,4300)>F(188,1000) and F(1,5)+F(7,4300)<W_high
delta=F(767,10000)
assert second-F(13,5)*(W_high-F(201,1000))-8*t-F(14,5)*w>delta
# Outward rational bounds for the final two variance estimates.
v=F(153,1000)
assert 2*delta-w>v
r=F(433589,10**6)
s=F(497995,10**6)
assert r*r<F(188,1000) and s*s<F(248,1000)
assert (4*r+s)**2*(1-t)>F(4983,1000)
assert 1-2*w+v*v>F(1022,1000)
print('Two rational dual lower bounds:',first,second)
