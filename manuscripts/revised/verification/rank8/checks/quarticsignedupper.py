"""Two large conjugates for a quartic supplementary orbit.

Use the trace equations and norm bounds in quarticsignedbounded
also when only the supplementary maximum has an initial upper bound.
All scale intervals and all ray lists are generated here.
"""
from collections import Counter, defaultdict
from math import gcd, isqrt

from quartic_field import (
    ONE, Field, scale, minus, rays, fourier_num, galois_units
)
from quartictracedual import radical, evaluate, gdisc
from quarticsignedjoint import invtraces, extended, root4, ceil
from quarticsignedbounded import (
    J, root, indicator, fields, keep, high, pairs, hook, front, perron
)
from quarticpluslists import divs

S = 10**5
L = 2*10**20


def limit(ds):
    """Upper bound for F by inversion on the two indicator columns."""
    need=2*J-sum(root(8,d) for d in ds)
    lo,hi=1,10**16
    while lo<hi:
        k=(lo+hi)//2
        if indicator(1+ceil(J,k))<need:hi=k
        else:lo=k+1
    return lo


def support(K,m,V,Z,l0,D,B):
    """Some scale interval passes the necessary Fourier inequalities."""
    if B==10**16:return True
    a,b,c=K.ds
    lo=max(l0,Z+1)
    hi=16*B//V[0]
    N=sum(root(4,d) for d in K.ds)
    N2=sum(root(8,d) for d in K.ds)
    H=root(gcd(b,2),b)+root(gcd(c,2),c)
    while lo<=hi:
        if K.sign(minus(scale(V,lo),scale(ONE,B)))>0:return False
        l=lo if hi-lo<5 else min(hi,lo+max(1,lo//12))
        t=J-ceil(J*Z,lo)
        u=J-J*Z//l
        C=[isqrt(max(0,J*J*gcd(d,4)//d-J*J*x//(32*m*m*l*l)))+1
           for d,x in zip(K.ds,D)]
        R=min(ceil(16*J,V[0]*lo),J)
        T=max(J-u,J//2,3*t-J)
        s=(J-isqrt(J*u)-1)//2
        P=max(0,s-4-H)
        X=max(0,t-4-C[1]-C[2])
        Y2=J*J*D[0]//(32*m*m*l*l)
        if (sum(C)+4>=t and a*(2*P*P+X*X+Y2)<=4*J*J
                and T<=N+indicator(1) and N2+indicator(1+R)>=2*J):
            return True
        lo=l+1
    return False


def supplementary(K,B,c):
    F=defaultdict(list)
    for w,n in rays(K,B,B,B):
        c['fray']+=1
        a=K.adjugate(w)
        M=a[0]//(4*n)
        assert a[0]%(4*n)==0 and M>0
        if M*w[0]>16*B:continue
        if any(K.sign(minus(w,x))<=0 for x in K.orbit(w)[1:]):continue
        C=fourier_num(K,a)
        l0=max([ceil(25*M,23)]+[isqrt(d*x//(32*n*n*gcd(d,4))) for d,x in zip(K.ds,C)])
        if K.sign(minus(scale(w,l0),scale(ONE,B)))>0:continue
        c['fr']+=1
        if not support(K,n,w,M,l0,C,B):continue
        c['fs']+=1
        U=galois_units(K,w,a,n)
        A=invtraces(K,U,a)
        X=tuple(t//(4*n) for t in A)
        assert all(t%(4*n)==0 for t in A)
        F[n].append((M,X,w,l0,a,U,C))
    return {m:(sorted(x[0] for x in rows),sorted(rows)) for m,rows in F.items()}


def primary(K,B,c):
    H=(L*S)**6*B**4
    for W,n in rays(K,H,S,L):
        c['ray']+=1
        a=K.adjugate(W)
        M=a[0]//(4*n)
        assert a[0]%(4*n)==0 and M>0
        if 25*M*W[0]<8*10**16 or M**4*n>H:continue
        Z=K.orbit(W)[1:]
        if any(K.sign(minus(W,x))<0 for x in Z):continue
        C=fourier_num(K,a)
        k1=min(25*M//2,root4(H//n))
        k0=max([M+1,ceil(4*10**16,W[0])]+
               [isqrt(d*x//(32*n*n*gcd(d,4))) for d,x in zip(K.ds,C)])
        if k0>k1 or K.sign(minus(scale(W,k1),scale(ONE,10**16)))<0:continue
        if any(K.sign(minus(scale(x,k0),scale(ONE,L)))>0 for x in Z):continue
        if sum(K.sign(minus(scale(x,k0),scale(ONE,S)))>0 for x in Z)>1:continue
        c['shape']+=1
        U=galois_units(K,W,a,n)
        A=invtraces(K,U,a)
        X=tuple(t//(4*n) for t in A)
        assert all(t%(4*n)==0 for t in A)
        g=gcd(M,*X)
        if k0>B*g:continue
        d=gdisc(K,U) if W not in Z else 0
        assert d%K.disc==0
        G=gcd(d//K.disc,g**4*n)
        k1=min(k1,root4(G*B**4//n))
        if k1<k0:continue
        c['first']+=1
        T=high(K,W,n,k0)
        if 2*T<J:continue
        lo=max(k0,ceil(3*M*J,J+T))
        hi=min(k1,M*J//(J-T)) if T<J else k1
        if lo>hi:continue
        if g>10**8:
            _,_,z=extended(K,U,a)
            assert z%(4*n)==0 and g%(z//(4*n))==0
            g=z//(4*n)
            if g*B<lo:continue
            G=gcd(G,g**4*n)
        c['second']+=1
        yield n*hi**4,W,n,a,M,lo,hi,C,U,X,g,d,G


def size(K,E):
    """Round the three nonprincipal lengths up, on a finer grid here."""
    w,n,k=E
    D=radical(K,10**80)
    a=K.adjugate(w)
    assert max(map(abs,a))<=a[0]
    def mx(x):
        y=evaluate(x,D)*10**24//(16*n*k*D[0])-4
        assert y>0
        return min(L,ceil(10**24,y))
    return sorted(mx(x) for x in K.orbit(a)[1:])


def retained(K,E,F,B,c):
    for row in hook(K,pairs(K,E,F,c,B,divs),c):
        W,n,h,V,m,l=row
        Z=K.orbit(W)[1:]
        if any(K.sign(minus(scale(x,h),scale(ONE,L)))>0 for x in Z):continue
        if sum(K.sign(minus(scale(x,h),scale(ONE,S)))>0 for x in Z)>1:continue
        c['bounds']+=1
        yield row


def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    c=Counter()
    todo=[]
    for key in fields():
        K=Field(*key)
        if not keep(K.ds,True,True):continue
        c['fields']+=1
        B=limit(K.ds)
        F=supplementary(K,B,c)
        if not F:continue
        c['used']+=1
        rows=list(retained(K,primary(K,B,c),F,B,c))
        if rows:todo.append((K,rows))
    print('Fields, support and supplementary rays',*(c[k] for k in ('fields','used','fray','fr','fs')))
    print('Primary rays and bounds',*(c[k] for k in ('ray','shape','first','second')))
    print('Scales, congruences and moments',*(c[k] for k in ('try','one','two','norm','unit','init','bounds')))
    for K,rows in todo:
        for opt in front(K,rows,c,size,divs):
            assert not perron(K,opt,c)
    print('Quotient rays, scales and projections',*(c[k] for k in
          ('rays','TP','matched','multiple','mass','proj','p','strict')))


if __name__=='__main__':
    run()
