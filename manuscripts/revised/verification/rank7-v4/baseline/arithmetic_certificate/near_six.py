"""Exact C6+6 realization via Izumi, Theorem 9.1. No trigonometric approximations."""
from fractions import Fraction as Q
from functools import cache

if not __debug__:
    raise SystemExit("Run with assertions enabled (no -O).")

@cache
def monomial(i,j,k):
    """Reduce t^i f^j w^k with f=sqrt(5), w=exp(pi*i/12)."""
    if i>=2:    # 8 t^2 = (1+f)(w^2+w^22)
        return sum(monomial(i-2,j+b,(k+s)%24) for b in (0,1) for s in (2,22))/8
    if j>=2:
        return 5*monomial(i,j-2,k)
    if k>=8:    # w^8 = w^4 - 1
        return monomial(i,j,k-4)-monomial(i,j,k-8)
    return Element({(i,j,k):Q(1)})


class Element(dict):
    """Sparse coefficients in the 2 by 2 by 8 monomial basis."""
    def __add__(self,other):
        if not isinstance(other,Element):
            other=other*one
        z=Element(self)
        for k,v in other.items():
            z[k]=z.get(k,0)+v
            if not z[k]:
                del z[k]
        return z
    __radd__=__add__

    def __neg__(self):
        return self*(-1)

    def __sub__(self,other):
        return self+(-other)

    def __rsub__(self,other):
        return other+(-self)

    def __mul__(self,other):
        if not isinstance(other,Element):
            return Element({k:v*other for k,v in self.items() if other})
        z=Element()
        for (i,j,k),a in self.items():
            for (p,q,r),b in other.items():
                z+=monomial(i+p,j+q,k+r)*(a*b)
        return z
    __rmul__=__mul__

    def __truediv__(self,n):
        return self*Q(1,n)


def W(k):
    return monomial(0,0,k%24)


one=W(0)
t=monomial(1,0,0)
f=monomial(0,1,0)
r2=W(3)+W(-3)
r3=W(2)+W(-2)
s=r2*r3
d=3+r3*f
d_inv=(r3*f-3)/6
G=range(6)
a=[W(2*k*k) for k in G]
c=W(-1)
x=(2-r3*(1+f))/4
y=(r2-s)*t/2
z=r2*(3+r3+f-r3*f)/8


def values(sign):
    i=W(6*sign)
    raw=[-s*d_inv, W(-sign)*(x+i*y), W(-4*sign)*(z+i*t),
         W(3*sign), W(-4*sign)*(z-i*t), W(-sign)*(x-i*y)]
    return [s*v/6 for v in raw]


def verify():
    b,bar=values(1),values(-1)
    assert s*s==6*one and d*d_inv==one
    assert c*c*c*sum(a)==s and b[0]*d==-one
    for h in G:
        assert a[h]==a[-h]
        assert a[h]*b[-h]==bar[h]
        assert b[h]*bar[h]==one/6-(h==0)*d_inv
        assert sum(W(4*h*g)*b[g] for g in G)==s*c*bar[h]
        for k in G:
            assert a[(h+k)%6]*W(-4*h*k)==a[h]*a[k]
            lhs=sum(b[(g+h)%6]*b[(g+k)%6]*bar[g] for g in G)
            assert lhs==W(4*h*k)*b[h]*b[k]-c*d_inv*s/6
    print("C6+6 verified. All six Fourier equations and 36 cubic equations hold.")


if __name__=="__main__":
    verify()
