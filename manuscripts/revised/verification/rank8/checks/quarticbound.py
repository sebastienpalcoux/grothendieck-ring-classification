"""Simple commutative rank eight with quartic dimension field, positive case.

After the analytic bound on the middle conductor, use the vacuum
and the three pairs containing it. The cyclic generator tests are
independent of any unit database or numerical approximation.
"""
from fractions import Fraction as Q
from math import prod, ceil
from functools import cache
from quartic_field import Field, relative_generator
from quartic import projection, root, conductors
from quarticdouble import hs


@cache
def hsum(ds, l):
    return hs(ds,Q(l))*Q(707107,10**6)


def interval(ds,x,y,cap=1):
    """Is [x,y] feasible? cap is an additional upper bound on 1/D."""
    a,b,c=ds
    norm=5*prod(ds)
    p=min(cap,root(4/(norm*x),3))
    modes=sum(projection(d,1,1) for d in ds)
    if x>modes+4*p:
        return False
    W=[(x-projection(d,2 if i and b==c else 1,1))/2
       for i,d in enumerate(ds)]
    q=root(Q(a,b*c))/b
    for _ in range(5):
        L=[max(Q(1,4000),w/2,w-p) for w in W]
        t=min(1/(norm*prod(L)),(1+min(1,p/L[0]))*q/L[1])
        p=min(p,Q(ceil(10**10*t),10**10))
    if x>modes+4*p:
        return False
    err=4*root(7*p)
    for j,u in [(2,1),(3,Q(129,100)),(4,Q(5,3)),(5,2)]:
        low=max(u,(j+2)*x-1,(j-2)*x+1,(j-5)*y+2)
        if low>hsum(ds,j)+4*(j+1)*p+err:
            return False
    return True


def viable(ds,cap=1):
    pts=Q(1,4),Q(3,10),Q(1,3),Q(1,2),Q(1)
    return any(interval(ds,x,y,cap) for x,y in zip(pts,pts[1:]))


@cache
def fields():
    out=[]
    for ds in conductors(1024):
        if not viable(ds):
            continue
        a,b,c=ds
        out.append(Field(ds))
        if ds in ((40,80,80),(65,65,65)):
            out.append(Field(ds,True))
    return out


def run():
    F=fields()
    C=[K for K in F if K.cyclic]
    for K in C:
        relative_generator(K.ds,K.alternate)
    print('Positive quartic, fields, cyclic, largest middle conductor',
          len(F),len(C),max(K.ds[1] for K in F))
    assert (len(F),len(C),max(K.ds[1] for K in F))==(500,92,895)
    A=[K for K in F if viable(K.ds,Q(1,10**20))]
    print('  above 10^20',len(A),sum(K.cyclic for K in A),
          max(K.ds[1] for K in A))
    assert (len(A),sum(K.cyclic for K in A),max(K.ds[1] for K in A))==(209,51,635)


if __name__=="__main__":
    run()
