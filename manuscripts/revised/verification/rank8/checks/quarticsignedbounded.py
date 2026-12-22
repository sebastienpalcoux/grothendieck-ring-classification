"""One supplementary orbit of four distinct signed lengths.

Only integer operations are used. All the conductor, ray and scale
lists are produced here from the field bounds.
"""
from bisect import bisect_left, bisect_right
from quartic_field import (
    ONE, Field, scale, minus, divide, rays, galois_units, fourier_num
)
from quartictracedual import radical, evaluate, gdisc
from quarticsignedjoint import invtraces, extended, root4, ceil
from quarticsignedmixed import rays0, pn
from quarticsignedmixedlists import divs

from math import gcd, isqrt, prod
from functools import cache
from quartic import conductors
from collections import Counter, defaultdict
J=10**16   # Grid for reciprocal and projection bounds.


def cubert(n):
    y=1<<((n.bit_length()+2)//3)
    x=0
    while y-x>1:
        z=(x+y)//2
        if z**3>n:y=z
        else:x=z
    return x


@cache
def root(a,b=1):
    return isqrt(a*J**2//b)+1


def indicator(x):
    return 8*x+4*(isqrt(7*x*J)+1)


def keep(ds,exact=False,small=False):
    a,b,c=ds
    delta=prod(ds)
    A,B,C=[root(gcd(d,4),d) for d in ds]
    L=8*(isqrt(isqrt(J**4//delta))+1)
    H=sum(root(2*gcd(d,4),d) for d in ds)
    if H+L<J:return
    if not exact:return True
    # Remaining bounds on each interval for t.
    M=sum(root(4,d) for d in ds)
    Hb=root(gcd(b,2),b)+root(gcd(c,2),c)
    def bd(t):
        """Upper bound for the least entry given a lower bound for the mass."""
        if not t:return J//400
        x=min(cubert(4*J**4//(t*delta))+1,L//8)
        m=(t-(max(B,C) if b!=c else root(2*gcd(b,4),b)))//4
        if m>0:
            x=min(x,isqrt(J**4//(delta*m*m))+1)
            x=min(x,(B*B+C*C)*root(a,b*c)//(J*m)+1)
        return x
    vals=[bd(i*J//100) for i in range(100)]
    for k in range(8,100):
        t=k*J//100;w=(99-k)*J//100
        x=vals[k];y=vals[99-k]
        if small:x=min(x,1)
        if H+4*(x+y)<J:continue
        X=max(0,t-4*x-B-C);Y=max(0,w-4*y-B-C)
        if X*X+Y*Y>A*A:continue
        T=max(J//2,w,3*t-J)
        if T>M+indicator(x):continue
        s=(J-root(k+1,100))//2
        p=min(x,cubert(4*J**4//(5*s*delta))+1) if s>0 else x
        P=max(0,s-4*p-Hb)
        if a*(2*P*P+X*X+Y*Y)>4*J*J:continue
        if a%2==0:
            U=root(4,b)+root(4,c)
            if a*(2*P*P+max(0,T-indicator(x)-U)**2+max(0,w-indicator(y)-U)**2)>4*J*J:continue
            if a*(2*P*P+X*X+Y*Y+max(0,w-t-J//100-indicator(x)+4*x-B-C)**2)>4*J*J:continue
        if sum(root(8,d) for d in ds)+indicator(x+y)<2*J:continue
        return True


def fields():
    S=[ds for ds in conductors(4096) if keep(ds)]
    T=[ds for ds in S if keep(ds,True)]
    print('Signed quartic pairs, conductor lists',len(S),len(T),max(ds[1] for ds in T))
    for ds in sorted(T,key=lambda z:z[1]):
        yield ds,False
        if ds in ((40,80,80),(65,65,65)):yield ds,True


def primary(K,c):
    H=10**16
    # E itself need not have degree four.
    for W,n in rays(K,H,10**5,H):
        c['first']+=1
        a=K.adjugate(W)
        M=a[0]//(4*n)
        assert M>0 and a[0]%(4*n)==0
        k1=min(25*M//2,16*H//W[0])
        if k1<=M:continue
        C=fourier_num(K,a)
        k0=max([M+1]+[isqrt(d*x//(32*n*n*gcd(d,4))) for d,x in zip(K.ds,C)])
        if k0>k1 or k0**4*n>H*H*10**10:continue
        Y=K.orbit(W)[1:]
        if any(K.sign(minus(W,x))<0 for x in Y):continue
        if K.sign(minus(scale(W,k0),scale(ONE,H)))>0:continue
        if sum(K.sign(minus(scale(x,k0),scale(ONE,10**5)))>0 for x in Y)>1:continue
        U=galois_units(K,W,a,n)
        A=invtraces(K,U,a)
        X=tuple(t//(4*n) for t in A)
        assert all(t%(4*n)==0 for t in A)
        g=gcd(M,*X)
        # Zero here means that the discriminant tests are omitted.
        d=gdisc(K,U) if W not in Y else 0
        assert d%K.disc==0
        G=gcd(d//K.disc,g**4*n)
        c['initial']+=1
        yield n*k1**4,W,n,a,M,k0,k1,C,U,X,g,d,G


def suppl(K,T,c):
    for w,n in rays(K,T,cubert(T)+1,isqrt(T)+1):
        c['tried']+=1
        a=K.adjugate(w);M=a[0]//(4*n)
        assert M>0 and a[0]%(4*n)==0
        if (M+1)**4*n>T:continue
        c['scale']+=1
        if any(K.sign(minus(w,x))<=0 for x in K.orbit(w)[1:]):continue
        c['max']+=1
        C=fourier_num(K,a)
        l0=max(M*25//23+int(M*25%23>0),max(isqrt(d*y//(32*n*n*gcd(d,4))) for y,d in zip(C,K.ds)))
        if l0**4*n>T:continue
        c['final']+=1
        yield w,n,a,M,l0,C


def fsieve(K,T,c):
    V=defaultdict(list)
    for row in suppl(K,T,c):
        w,m,a,Z,l0,F=row
        U=galois_units(K,w,a,m)
        A=invtraces(K,U,a)
        Y=tuple(t//(4*m) for t in A)
        assert all(t%(4*m)==0 for t in A)
        V[m].append((Z,Y,w,l0,a,U,F))
    return {m:(sorted(x[0] for x in rows),sorted(rows)) for m,rows in V.items()}


def pairs(K,E,F,c,upper=None,divisors=divs):
    # R=k/l divides g. The trace condition fixes l once R and Z are given.
    for T,W,n,a,M,k0,k1,C,U,X,g,d,G in E:
        for m,(keys,table) in F.items():
            if isqrt(n*m)**2!=n*m:continue
            if m>G*n*g**4:continue
            for R in divisors(g):
                H,r=divmod(n*R**4,m)
                if r or G%H:continue
                c['R']+=1
                assert isqrt(H)**2==H
                k2=min(k1,root4(d**6*(H-1)**4//n)) if H>1 and d else k1
                if k2<k0:continue
                A=M//R;x,y,z=(t//R for t in X)
                a0=bisect_left(keys,ceil(k0,R)-A)
                a1=bisect_right(keys,k2//R-A)
                if a0>=a1:continue
                c['try']+=a1-a0
                for j in range(a0,a1):
                    Z,Y,V,l0,b,Q,D=table[j]
                    l=Z+A
                    if l<l0 or (x+Y[0])%l:continue
                    c['one']+=1
                    if (y+Y[1])%l or (z+Y[2])%l:continue
                    c['two']+=1
                    k=R*l
                    if (m*l**4)%K.disc or (n*k**4)%K.disc:continue
                    if H>1 and d**6*(H-1)**4%(n*k**4):continue
                    if any(t*(a1*(m*l)**2+b1*(n*k)**2)>32*gcd(t,4)*(n*k*m*l)**2 for t,a1,b1 in zip(K.ds,C,D)):continue
                    c['norm']+=1
                    if upper is None:
                        if K.sign(minus(scale(W,k),scale(ONE,10**16)))>0:continue
                    else:
                        if K.sign(minus(scale(V,l),scale(ONE,upper)))>0:continue
                        if K.sign(minus(scale(W,k),scale(ONE,10**16)))<0:continue
                    A0,X1,g1=extended(K,U,a);A1,Y1,h=extended(K,Q,b)
                    if any((g1*x*m+h*y*n*R)%(4*n*m*k) for x,y in zip(X1,Y1)):continue
                    c['unit']+=1
                    yield W,n,k,V,m,l


def approx(K,w,n,k):
    """Upper bounds within five grid points, in Galois order."""
    a=K.adjugate(w)
    D=radical(K,10**80)
    assert max(map(abs,a))<=a[0]
    return [evaluate(x,D)*J//(16*n*k*D[0])+2 for x in K.orbit(a)]


def high(K,w,n,k):
    ds=K.ds
    x=approx(K,w,n,k)
    def cap(h,d,y):return root(4*h,d)+4*y+2*root(7*y,J)
    v=sum(x)-max(x)
    return min(cap(1,max(ds),v),
               *(cap(1+int(K.cyclic and i>1),d,x[0]+x[i])
                 for i,d in enumerate(ds,1)))


def hook(K,R,c):
    for row in R:
        W,n,k,V,m,l=row
        t=K.adjugate(W)[0]*J//(4*n*k)
        bu=max(J-t-1,3*t-J,J//2)
        if high(K,W,n,k)<bu:continue
        c['coarse']+=1
        if high(K,V,m,l)<J-t-1:continue
        c['suppl']+=1
        if n*k**4<5*K.disc:continue
        c['init']+=1
        yield row


def size(K,E):
    return sorted(ceil(J,max(x-5,1)) for x in approx(K,*E)[1:])


def front(K,rows,c,size=size,divs=divs):
    # In this pass E=hW, F=lV, alpha=k*v.
    r=max(n*h**3*16//W[0]+1 for W,n,h,V,m,l in rows)
    g=min(r,max(size(K,row[:3])[1] for row in rows))
    keys=[]
    for row in rows:
        W,n,h,V,m,l=row
        R=h//l;H=n*R**4//m
        a=K.adjugate(W);M=a[0]//(4*n)
        b=K.adjugate(V)
        norm=n*h**4
        C=fourier_num(K,a);D=fourier_num(K,b)
        T=high(K,W,n,h)
        Z=32*n*n*h*h
        lim=16*max(size(K,row[:3]))
        keys.append((lim,row,norm,a,M,R,H,C,D,T,Z))
    keys.sort()
    lims=[x[0] for x in keys]
    for v,z in rays0(K,r,g,c):
        for lim,row,norm,a,M,R,H,C,F,T,Z in keys[bisect_right(lims,v[0]):]:
            W,n,h,V,m,l=row
            if norm%(K.disc*z):continue
            y=pn(K,a,v)
            if y>=n*h:continue
            assert y>0 and y%n==0
            y//=n
            upper=min((h-1)//y,root4(norm//(5*K.disc*z)))
            if upper<=0:continue
            c['matched']+=1
            U=K.orbit(v)
            xy=tuple(pn(K,a,t)//n for t in U)
            x=R//gcd(R,*xy)
            if x>upper:continue
            c['multiple']+=1
            low=max(1,(h-isqrt(M*h)-1)//(2*y))
            if x>upper or low>upper:continue
            b=K.mul(a,v)
            P=fourier_num(K,b)
            if upper//x<500:
                vals=(k for k in range((low+x-1)//x*x,upper+1,x) if h%k==0)
            else:
                vals=(k*x for k in divs(h//x) if low<=k*x<=upper)
            for k in vals:
                if norm%(K.disc*k**4*z) or norm%(2*k**4*z):continue
                s=k*y
                if (h-2*s)**2>M*h:continue
                c['mass']+=1
                if (T*h*h<J*(6*s*s-6*s*h+2*h*h) or
                    (T*h-J*M)*s*(h-s)<J*((4*M-3*h)*s*(h-s)+h*(h-M)**2)):continue
                if (4*M-3*h)*s*(h-s)+h*(h-M)**2>h*s*(h-s):continue
                if any(d*((f+2*p*k*k)*(m*l)**2+w*(n*h)**2)>4*Z*(m*l)**2
                       or d*p*k*k>gcd(d,2)*Z or d*f*Z>(2*Z-d*p*k*k)**2
                       for d,f,w,p in zip(K.ds,C,F,P)):continue
                c['proj']+=1
                if K.sign(minus(scale(v,k),ONE))>=0:continue
                if any(K.sign(minus(b,b0))>=0 for b0 in K.orbit(b)[1:]):continue
                Y=K.mul(W,K.adjugate(v))
                if any(t%(z*k) for t in scale(Y,h)):continue
                D=divide(scale(Y,h),z*k)
                if not K.integral(D):continue
                c['p']+=1
                yield row,k,v,z,D


def perron(K,opt,c):
    row,k,v,z,D=opt
    W,n,h,V,m,l=row
    U=galois_units(K,W,K.adjugate(W),n)
    Z=galois_units(K,V,K.adjugate(V),m)
    QD=galois_units(K,D,K.adjugate(D),n*h**4//(z*k**4))
    if any(K.sign(minus(QD[i],y))<=0 for i in [1,2,3]
           for x in [U[i],Z[i]] for y in K.orbit(x)):return False
    c['strict']+=1
    return True


def generate():
    c=Counter()
    D={}
    for key in fields():
        K=Field(*key)
        E=list(primary(K,c))
        c['fields']+=1
        if not E:continue
        F=fsieve(K,max(x[0] for x in E),c)
        out=list(hook(K,pairs(K,E,F,c),c))
        if out:D[key]=out
    print('Fields and primary rays',c['fields'],c['first'],c['initial'])
    print('Supplementary rays and scales',c['tried'],c['final'],c['try'])
    print('Pairing and moments',*(c[k] for k in ('one','two','norm','unit','init')))
    return D


def test(D):
    c=Counter()
    end=[]
    for key,rows in D.items():
        K=Field(*key)
        for opt in front(K,rows,c):
            if perron(K,opt,c):end.append((key,opt))
    print('Quotient rays and matches',*(c[k] for k in ('rays','TP','matched','multiple','mass')))
    print('Joint projections, integral, strict',*(c[k] for k in ('proj','p','strict')))
    return end


def finish(end):
    out=[]
    for key,opt in end:
        K=Field(*key)
        row,k,v,z,D=opt
        W,n,h,V,m,l=row
        H=n*(h//l)**4//m
        A=scale(v,k)
        C=prod(K.elementary(minus(A,x))[-1]//16**4 for x in K.orbit(A)[1:])
        if C%(K.disc*H):
            out.append((H,'index'))
            continue
        j=K.ds.index(8)+1
        a=approx(K,W,n,h)
        b=approx(K,V,m,l)
        assert 0<250*(a[0]+a[j]+b[0]+b[j])<J
        out.append((H,'pair'))
    assert sorted(out)==[(1,'pair'),(1,'pair'),(324,'index'),(10673289,'index')]
    print('Index or conductor eight',sorted(out))


def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    finish(test(generate()))


if __name__=='__main__':
    run()
