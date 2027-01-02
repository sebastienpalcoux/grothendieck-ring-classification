"""Independent exclusion of the (5,8,8) case in 10^60 < D <= 10^600.
Only ordinary integer operations, no input files. This enumeration uses
Z[f] + Z[f]b, f=(1+sqrt(5))/2 and b=2*cos(pi/10). It does not require
primitivity, 40|D, computation of ray representatives or quartic inversion.
Run with python3 -BES. Assertions must be enabled.
"""
from math import isqrt
from collections import Counter
from bisect import bisect_left,bisect_right

if not __debug__: raise RuntimeError("Enable assertions")
def add(a,b): return a[0]+b[0],a[1]+b[1]
def z(k,a): return k*a[0],k*a[1]
def sub(a,b): return add(a,z(-1,b))
def mul(a,b):
    u,v=a
    x,y=b
    return u*x+v*y, u*y+v*(x+y)
def bar(a): return a[0]+a[1],-a[1]
def N(a): return mul(a,bar(a))[0]
def tr(a): return 2*a[0]+a[1]
def floor(a):
    b=a[1]
    return (tr(a)+(isqrt(5*b*b) if b>=0 else -1-isqrt(5*b*b)))//2
def sign(a):
    if a==(0,0):return 0
    return 1 if floor(a)>=0 else -1
def xy(p,q):
    u,v=p
    a,b=q
    return add(mul(u,a),mul(mul(v,b),(2,1))),add(mul(u,b),mul(v,a))
def inv(p):
    return p[0],z(-1,p[1]) # only used for relative units
def sig(p):return bar(p[0]),mul((-1,1),bar(p[1]))
def orient(p):
    # For positive relative norm one, p > 1 iff the b-coefficient is positive.
    return sign(p[1])
one=((1,0),(0,0))
U=((3,2),(0,2))
V=sig(U)
assert sig(V)==inv(U) and xy(U,inv(U))==one
assert orient(U)==1 and orient(V)==-1
assert floor(z(2,U[0]))==12  # 12<U via U+U^-1>12+1/12
assert sign(sub(z(24,U[0]),(145,0)))>0
P,T,F=10**600,223,10**60
assert 12**560>P*T and 12**3>T
u={0:one}
for i in range(1,1001):
    u[i]=xy(u[i-1],U)
    u[-i]=inv(u[i])
# 464/1000 < -log(V)/log(U) < 465/1000, proven in the field.
assert orient(xy(u[464],sig(u[1000])))<0<orient(xy(u[465],sig(u[1000])))
# Independent check of the short-vector argument giving the full unit lattice:
# In the reduced log parallelogram max(R,R^-1) <= sqrt(U/V) at both places.
# U/V+2+V/U=(2+2 sqrt(5))^2 < (13/2)^2.
w=xy(U,inv(V))
assert add(z(2,w[0]),(2,0))==(16,16)
assert sign(sub((169,0),z(4,(16,16))))>0
# For trace L=(a+b sqrt5)/2, assume b>0. If b=0 the unit is quadratic.
possible=[]
for a in range(4,14):
    for b in (1,2):
        if ((a-b)%2==0 and (a-4)**2>=5*b*b and (13-a)**2>=5*b*b):
            L=((a-b)//2,b)
            n=N(sub(mul(L,L),(4,0)))
            assert (5*isqrt(n//5)**2!=n)
            possible.append((a,b,n))
assert possible==[(7,1,29),(9,1,205)]
# r=f^(2n) <= PT, r>F/T^2. Enumerate positive exponents.
f=(0,1)
assert N(f)==-1 and mul(f,f)==(1,1) and 5**1600>P*T*2**1600
fm=[(1,0)]
for n in range(1600): fm.append(mul(fm[-1],(-1,1)))
floors=[floor(bar(mul(a,a))) for a in fm]
assert sorted(floors)==floors
c=Counter()
saved=[]
for i in range(-560,561):
    # |464i+1000l| <= 3000+|i|. Always use a wider interval.
    k=(-464*i)//1000
    for l in range(k-4,k+6):
        R=xy(u[i],sig(u[l]))
        if orient(R)<=0: continue
        t=z(2,R[0])
        if floor(bar(t))>T+1 or floor(t)>P+1 or T*(floor(t)+1)<F:continue
        c['relative']+=1
        G=add(t,(2,0))
        # Norm(G) must be an integer square, or 5 times an integer square.
        ng=N(G)
        m=1 if isqrt(ng)**2==ng else 5
        a=isqrt(ng//m)
        if m*a*a!=ng:continue
        c['square_class']+=1
        K=(a,0) if m==1 else (-a,2*a)
        # t/2 <= R <= t and 1/T^2 <= r/R <= T^2.
        j0=bisect_left(floors,floor(t)//(2*T*T))
        j1=bisect_right(floors,(floor(t)+1)*T*T)
        for n in range(max(1,j0),j1):
            if (n%2==0)!=(m==1):continue
            c['trace_ray']+=1
            H=mul(G,fm[n])
            assert N(H)==N(K)
            B=add(H,K)
            # A=p+p^j=11/20 H/(H+K). Need 1-2s+Tr_F(A t) integral and >=1.
            den=N(B)
            J=mul(H,bar(B))
            assert tr(J)==den!=0
            tau,rem=divmod(11*tr(mul(t,J))-2*den,20*den)
            if rem or tau<1:continue
            c['moment']+=1
            saved.append((i,l,n))
print('Relative unit lattice check',possible)
print('Independent quartic finite enlargement',dict(c))
print('First survivors at U_j^2',saved[:5])
assert c=={'relative':1755, 'square_class':1755, 'trace_ray':20343} and not saved
