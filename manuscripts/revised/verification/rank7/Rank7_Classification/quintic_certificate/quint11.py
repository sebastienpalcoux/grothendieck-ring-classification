"""Exact arithmetic in the real cyclotomic field of conductor eleven."""
ONE=(-1,)*5
basis=[tuple(int(k==i) for k in range(5)) for i in range(5)]
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def sm(a,x):return tuple(a*v for v in x)
def sub(x,y):return add(x,sm(-1,y))
def period(j):
    for i in range(5):
        if j%11 in (2**i%11,-2**i%11): return basis[i]
    assert j%11==0
    return sm(2,ONE)
structure=[[add(period(2**i+2**j),period(2**i-2**j)) for j in range(5)] for i in range(5)]
def mul(x,y):
    return tuple(sum(a*b*structure[i][j][k] for i,a in enumerate(x) for j,b in enumerate(y)) for k in range(5))
def sigma(x):return x[1:]+x[:1]
def inverse(x,norm=1):
    a=x;z=ONE
    for _ in range(4):
        a=sigma(a);z=mul(z,a)
    assert mul(x,z)==sm(norm,ONE)
    return z
def dual(x):
    return tuple(11*a-2*sum(x) for a in x)
