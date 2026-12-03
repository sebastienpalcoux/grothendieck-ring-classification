import sympy as S
from itertools import product
from sympy.polys.numberfields import field_isomorphism
x=S.Symbol('x')
P=x**3+x*x-2*x-1
ts=S.CRootOf(P,2)
U=S.Matrix([[0,0,1],[1,0,2],[0,1,-1]])
I=S.eye(3)
def emb(p):
    m,d,n=p
    c=field_isomorphism(S.CRootOf(x**3-m*x*x+d*x-n,2),ts)
    print(c,flush=True)
    T=U;out=[]
    for _ in range(3):
        v=sum((v*T**i for i,v in enumerate(c[::-1])),S.zeros(3));out.append(v)
        T=T**2-2*I
    return out
def run(p,pp):
    ds=emb(p);js=emb(pp)
    val=sum((r[0].inv()*(r[0]*r[1].inv()-I)**2 for r in (ds,js)),S.zeros(3)).trace()
    assert val == {8820:S.Rational(1851,2), 13860:S.Rational(2167,9)}[p[0]]
if __name__=='__main__':
    run((8820,76832,153664),(196,1568,3136))
    run((13860,142884,285768),(28,196,392))
