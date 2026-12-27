"""The Hecke dual table from its exact character rows."""
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise SystemExit("Run with assertions enabled (no -O).")

# pairs in Z[phi]
def add(x,y):return x[0]+y[0],x[1]+y[1]
def mul(x,y):return (x[0]*y[0]+x[1]*y[1],x[0]*y[1]+x[1]*y[0]+x[1]*y[1])
def scale(x,k):return x[0]*k,x[1]*k
def conj(x):return (x[0]+x[1],-x[1])
def norm(x):return mul(x,conj(x))[0]
def div(x,y):return scale(mul(x,conj(y)),Q(1,norm(y)))
def pp(i):
    if i<0:return scale(conj(pp(-i)),(-1 if i%2 else 1))
    a=(1,0)
    for _ in range(i):a=mul(a,(0,1))
    return a
def positive(x):
    a=2*x[0]+x[1];b=x[1]
    if b==0:return a>0
    if a*b>=0:return b>0
    return (a>0) if a*a>5*b*b else b>0

def H_value(m,k):
    return scale(mul(pp(m),(-1,2) if m%2 else (1,0)),k)

FRAME=((1,-1,0,0,1,1,1),(1,1,-3,1,2,0,-2),
       (-1,0,-1,2,-1,1,1),(1,-1,0,0,0,-2,0))
def tensor(verbose=False):
    f=(1,1,1,1,0,0,0)
    x,y,p,q=FRAME
    s=Q(3,10)
    a=(9,1,-5,-5,-11,4,-1)
    b=(0,4,-2,-2,1,-2,5)
    sign=[1,1,-1,-1,1,-1,1]
    for i,j in product(range(7),repeat=2):
        z=Q(f[i]*f[j],4)+Q(x[i]*x[j],5)+Q(y[i]*y[j],20)
        z+=Q(2*p[i]*p[j]+p[i]*q[j]+q[i]*p[j]+3*q[i]*q[j],15)
        assert 1*(i==j)-z==s*Q(a[i]*a[j]+5*b[i]*b[j],81)
    u=mul((-1,2),pp(6))
    rows=[[(j,0) for j in w] for w in (f,x,y)]
    H=[mul((0,1),z) for z in zip(p,q)]
    D=[scale(add((c,0),scale(u,e)),Q(1,9)) for c,e in zip(a,b)]
    rows.extend([H,list(map(conj,H)),D,list(map(conj,D))])
    rows=[[scale(w,t) for w,t in zip(row,sign)] for row in rows]
    assert all(positive(w) for w in rows[5])
    assert all(y.denominator==1 for w in rows[5] for y in w)
    deg=[(4,0),(5,0),(20,0),H_value(2,15),conj(H_value(2,15)),H_value(6,60),conj(H_value(6,60))]
    for i,j in product(range(7),repeat=2):
        assert dot_field(rows[i],rows[j])==(deg[i] if i==j else (0,0))
    N=[[[0]*7 for _ in range(7)] for _ in range(7)]
    for i,j,k in product(range(7),repeat=3):
        t=dot_field([mul(w[i],w[j]) for w in rows],[div(w[k],h) for w,h in zip(rows,deg)])
        assert not t[1] and t[0].denominator==1 and t[0]>=0
        N[i][j][k]=int(t[0])
    assert max(n for M in N for L in M for n in L) == 10
    assert rows[5] == [(1,0),(5,8),(3,4),(3,4),(0,2),(2,4),(6,10)]
    if verbose:
        print('Perron row',[(int(x),int(y)) for x,y in rows[5]])
        print('Maximum',max(n for M in N for L in M for n in L))
    return N

def dot_field(x,y):
    v=(0,0)
    for a,b in zip(x,y):
        v=add(v,mul(a,b))
    return v

if __name__ == '__main__':
    tensor(verbose=True)
