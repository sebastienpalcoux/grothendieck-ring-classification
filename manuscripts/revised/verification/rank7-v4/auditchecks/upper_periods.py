"""Use integer determinants for the period tests, with no cyclotomic
modulus and no pruning by symmetry. Bounds on the three real cubic roots
and on sqrt(7) are rational intervals. Standalone, standard library.
"""
from itertools import product,combinations
from fractions import Fraction as Q
from math import isqrt
from functools import cache
from collections import Counter
from number import Field,peval
if not __debug__:raise RuntimeError('Assertions required')
def det(A):
    M=[list(row) for row in A]
    n=len(M)
    old=s=1
    for k in range(n-1):
        j=next((j for j in range(k,n) if M[j][k]),None)
        if j is None:return 0
        if j!=k:M[j],M[k]=M[k],M[j];s=-s
        t=M[k][k]
        for j in range(k+1,n):
            f=M[j][k]
            for l in range(k+1,n):
                a=t*M[j][l]-f*M[k][l]
                assert a%old==0
                M[j][l]=a//old
        old=t
    return s*M[-1][-1]
def trace(R,x):return sum(row[i] for i,row in enumerate(R.matrix(x)))
def weights(R):
    v=[R.x]
    for i in range(R.n-1):v.append(R.add(R.mul(v[-1],v[-1]),R.const(-2)))
    assert R.add(R.mul(v[-1],v[-1]),R.const(-2))==v[0] and R.add(*v)==R.const(-1)
    p=2*R.n+1
    assert all(trace(R,R.mul(a,b))==p*(i==j)-2 for i,a in enumerate(v) for j,b in enumerate(v))
    return v
def thirteen():
    R=Field([1,1,-5,-4,6,3,-1])
    A=[R.matrix(v) for v in weights(R)]
    # Enumerate the entire sphere using the remaining sum and sum of squares.
    def visit(c,r,t,N):
        h=6-len(c)
        if r*r>h*t:return
        if h==1:
            yield c+(r,)
            return
        for x in range(-isqrt(t),isqrt(t)+1):
            yield from visit(c+(x,),r-x,t-x*x,N)
    def calc(m,v):
        M=[[2*m*(i==j) for j in range(6)] for i in range(6)]
        for x,B in zip(v,A):
            for i,row in enumerate(B):
                for j,b in enumerate(row):M[i][j]-=x*b
        return det(M)
    allm=[m for m in range(1,11) if m**6%13==12]
    assert allm==[2,5,6,7,8]
    many=first=0
    for m in allm:
        count=ct=0
        for v in visit((),0,5*m*m//6,m):
            assert max(map(abs,v))*6<=5*m
            assert calc(m,v)!=1,(m,v)
            ct+=v[0]==min(v)
            count+=1
        print('13',m,count,'all orders,',ct,'least coefficient first')
        many+=count;first+=ct
    assert first==17293
    print('13 total',many,first,'no norm one')
R=Field([1,1,-2,-1]);e=weights(R)
B=[R.add(R.one,R.scale(x,-3),R.scale(e[(i+1)%3],-1)) for i,x in enumerate(e)]
for b,r in zip(B,e):
    # 7*(1-1/(2-b_i)).
    assert R.mul(b,R.add(R.const(2),R.scale(r,-1)))==R.scale(R.add(R.one,R.scale(r,-1)),7)
assert all(trace(R,R.mul(b,c))==49*(i==j) for i,b in enumerate(B) for j,c in enumerate(B))
def norm(a,b,c):
    # Columns for multiplication in the cubic field.
    e,f,g=b-c,2*b-c,a-b+3*c
    return a*((a+2*c)*g-e*f)-c*(b*g-c*f)+e*(b*e-c*(a+2*c))
def conv(X,r):
    u=R.add(*(R.scale(b,y) for b,y in zip(X,r)))
    return R.mul(u,u)
@cache
def e2(r):return conv(e,r)
@cache
def b2(r):return conv(B,r)
def length(r):return sum((x-y)**2 for x,y in combinations(r,2))//2
def scan(k,s,L,M,tests):
    d=7*k
    A=isqrt(M)
    u0=isqrt((s*s+2*L)//3)
    W=[(v,b2(v)) for v in product(range(-A,A+1),repeat=3) if sum(v)**2<=M and length(v)<=M]
    norms={z*49**3 for z in tests}
    for i,j in product(range(-u0,u0+1),repeat=2):
        u=i,j,s-i-j
        if length(u)>L:continue
        x,y,z=(a*49 for a in e2(u))
        for w,(a,b,c) in W:
            # N_{K/Q}(X) = N_{L/Q}(A^2-d*B^2).
            n=norm(x-d*a,y-d*b,z-d*c)
            if n in norms:
                assert n==det(R.matrix((x-d*a,y-d*b,z-d*c)))
                yield u,w,n//49**3
def isolate(lo,hi):
    a=Q(lo);b=Q(hi)
    assert peval(R.f,a)*peval(R.f,b)<0
    for _ in range(58):
        t=(a+b)/2
        if peval(R.f,a)*peval(R.f,t)<0:b=t
        else:a=t
    return a,b
root=[isolate(1,2),isolate(-1,0),isolate(-2,-1)]
def mult(x,y):
    t=[a*b for a,b in product(x,y)]
    return min(t),max(t)
def scalar(n):return n,n
def add(*v):return tuple(map(sum,zip(*v)))
assert all(mult(x,x)[0]-2<=root[(i+1)%3][1] and root[(i+1)%3][0]<=mult(x,x)[1]-2 for i,x in enumerate(root))
M=1<<56
g=isqrt(7*M*M)
d7=Q(g,M),Q(g+1,M)
W=[mult(mult(d7,scalar(Q(1,7))),add(scalar(1),mult(scalar(-3),x),mult(scalar(-1),root[(i+1)%3]))) for i,x in enumerate(root)]
def intervals(u,w,j):
    return add(*(mult(scalar(-x),root[(i+j)%3]) for i,x in enumerate(u)),
               *(mult(scalar((-1)**j*x),W[(i+j)%3]) for i,x in enumerate(w)))
def seven():
    small=set()
    for k,m in product((1,2),range(1,7)):
        for u,v,n in scan(k,6*k*m,(k*m)**2,m*m,[k**3]):
            small.add((k,m,u,v))
    assert len(small)==6 and all((k,m,u,sorted(map(abs,v)))==(1,1,(2,2,2),[0,0,1]) for k,m,u,v in small)
    print('7 low',len(small),'one orbit')
    count=0
    for T in (20,34,48):
        r=T*T//28
        stats=Counter()
        for u,w,n in scan(1,T//2,r,r,(j**6 for j in range(1,1+T//6))):
            stats['norm']+=1
            if not any(w):continue
            L=[intervals(u,w,j) for j in range(6)]
            if any(b<=0 for a,b in L) or L[0][0]>=1 or any(L[0][0]>b for a,b in L[1:]):continue
            stats['possible positive minimum']+=1
            caps=[1,36,4,Q(11,2),36,5]
            if not any(all(a<caps[(s*j)%6] for j,(a,b) in enumerate(L)) for s in (-1,1)):continue
            assert min(a for a,b in L[1:])>L[0][1] and L[0][0]>0
            count+=1
            stats['caps']+=1
            x,y=sorted(a for a,b in L[1:])[:2]
            excess=Q('0.46')*x+(Q(6,7)-Q('0.460002'))*y-Q(6,7)
            assert excess>0
            print('7 high T',T,u,w,'norm',n,'lower excess in millionths',int(excess*10**6))
        print('7 high',T,dict(stats))
    assert count==6
def eleven():
    K=Field((1,1,-4,-3,3,1))
    C=weights(K)
    # y=-sum v_i*b_i. Without choosing a cyclic orientation.
    V=[x for x in product(range(-4,5),repeat=5) if sum(x)==9 and sum(y*y for y in x)<=17]
    assert len(V)==5 and all(sorted(v)==[1,2,2,2,2] for v in V)
    E={K.add(*(K.scale(b,j) for b,j in zip(C,u))) for u in product((-1,0,1),repeat=5)
       if 0<11*sum(t*t for t in u)-2*sum(u)**2<=11}
    assert E=={K.scale(v,k) for v,k in product(C+[K.one],(1,-1))}
    print('11',len(V),'vectors and',len(E),'nonzero short elements')
if __name__=='__main__':
    eleven();seven();thirteen()
