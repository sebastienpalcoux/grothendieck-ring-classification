"""Large rational pole beside four and a quadratic pair. Exact interval tests."""
from fractions import Fraction as F
from functools import cache
from quarticfour import ds, TWO, high, bound, windows, root
from quarticlarger import indices, ab
from quartic_field import quadratic_rays
from math import gcd,isqrt
from collections import Counter
@cache
def short(d,cap=10**6):
    w=[]
    for v,X,Y,r in quadratic_rays(d,cap,1):
        if not Y:continue
        u=X//v
        t=(2*d*d*Y*Y)//(v*v)
        A=max(2*u,isqrt(t))
        B=min((2*cap)//X,10000*u//809)
        for m in range(A,B+1):
            if m*m*v*v<2*d*d*Y*Y:continue
            if (2*cap-m*X)**2<d*(m*Y)**2:continue
            T=m*X;U=m*Y;N=m*m*v
            if T%d or T<2*d or N%d:continue
            if d%2:
                if (U-T//d)%2 or (T-2*U+T//d)%4:continue
            elif T%4 or U%2:continue
            w.append((v,X,Y,m))
    return w
def iw(d,v,X,Y,m):
    T=m*X;U=m*Y;N=m*m*v
    z=F(T,N)
    if N%2:
        assert d%2
        if d%8==1:yield (2,0,z,F(U,N),z)
        else:
            # F+/F- = ((X²−2v)+XY√d)/(2v)
            J=(X*X-2*v)//v
            yield J,X*Y//v,z,-F(U,N),(J-1)*z
        return
    for a in range(-isqrt(8*T),isqrt(8*T)+1):
        w=a*U//T
        r=1+isqrt(32*N//(d*T))
        for b in range(w-r,w+r+1):
            if d*b*b>8*T:continue
            E=T*(a*a+d*b*b)-2*d*a*b*U
            if E>32*N:continue
            if (b-T//d)%2:continue
            if d%2:
                if (2*(a-b)-T+2*U-T//d)%8:continue
            elif (2*a-T)%8:continue
            k=a*T-d*U*b
            y=a*U-b*T
            if 4*k*k+(2*N-2*k)**2>8*N*N:continue
            if d*d*y*y>2*N*N*gcd(4,d):continue
            # compare Vw over A,H,w and P, bound v
            yield a,b,F(k,2*N),F(y,2*N),F(E,4*N)
@cache
def pre(d):
 return [(p,i)for p in high() for i in indices(p)if p[i][0]==d]
def tail(B=10**4):
 M=Counter();O=[]
 for d in sorted({p[i][0] for p in high() for i in indices(p)}):
    for v,X,Y,m in short(d,2000):
        T=m*X;U=m*Y;N=m*m*v
        z=F(T,N);q=F(U,N)
        if z<F(2059,10000)-F(1,B): continue
        s=F(3,4)-z-F(1,B)
        M["pw"]+=1
        P=[(p,i)for p,i in pre(d)if s<=bound(p,2) and s<=ab(p,i,1,0)[0]+root(F(1,d)-2*d*q*q)]
        if not P:continue
        M["ph"]+=len(P)
        for a,b,r,y,E in iw(d,v,X,Y,m):
            M["pairs"]+=1; q0=1-r
            L0=s*s+F(1,4)+2*z*z
            if E>8:continue
            qmin=max(q0-root((8-E)/B),2*s-F(1,2),3*L0-1-s-F(1,B),1-2*s-F(2,B))
            qmax=min(q0+root((8-E)/B),F(1))
            if qmin>qmax or qmin*qmin>(8-E)*(s+F(1,B)):continue
            M["sur"]+=1
            for p,i in P:
                if not all(testdir(p,i,l,n,s,qmin,q,y) for l,n in TWO):continue
                M["H2"]+=1
                R=max(5*s-2*qmax-1,s+(qmin-1)/2,4*L0-s-qmax-1-F(1,B),12*L0-5*s-3*qmax-3-F(5,B))
                if any(l*s+n*qmin+R>g+F(2,5)for l,n,g in windows(p)[1]):continue
                O.append((ds(p),d,v,X,Y,m,a,b,z,r))
 return M,O

def testdir(p,i,l,n,s,q,U,y):
    d=p[i][0];C,H,err=ab(p,i,l,n)
    K=H-2*d*(l*U+n*y)**2
    return K>=0 and (l*s+n*q<=C or (l*s+n*q-C)**2<=K)


def run():
    C,O=tail()
    print('Four with rational pole at least 10000',C['pw'],C['ph'],C['pairs'],C['sur'],C['H2'],len(O))
    assert len(O)==24
    cnt=Counter()
    for fields,d,v,X,Y,m,a,b,z,r in O:
        if r==F(1,2):
            assert z==F(1,4) and m<=8
            cnt['saturation']+=1
        elif m in (3,6,7):
            l=3 if m in (3,6) else 7
            assert X*Y*d%l and all(d0%l for d0 in fields)
            cnt['odd']+=1
        elif m==10:
            assert (d,v,X,Y)==(5,1,3,1)
            assert fields in [(5,8,40),(5,15,15)]
            cnt['inert']+=1
        else:
            assert (d,v,X,Y,m,a,b)==(5,5,10,4,8,14,6)
            assert fields in [(5,8,40),(5,15,15)]
            cnt['parity']+=1
    print('  exclusions',sorted(cnt.items()))


if __name__=='__main__':run()
