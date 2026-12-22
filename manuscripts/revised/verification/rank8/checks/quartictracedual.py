"""A trace dual in the two rank-four dimension orbits of rank eight.

The primitive rays and field operations use quartic_field. Vectors describing
delta in the three-dimensional trace-zero space have actual coordinates
in the radical basis, without the default factor 1/16.
"""
from collections import Counter
from fractions import Fraction as Q
from math import gcd, isqrt, lcm, prod
from quartic import conductors
from quarticfour import factors
from quartic_field import (
                ONE, Field, cyclic_data, divide, fourier_num, galois_units,
                hnf, integral_basis, minus, plus, rays, scale
)


def fields():
    for ds in conductors(141):
        if max(ds)>140:continue
        a,b,c=ds
        if not any(236**2*d<=10**6*gcd(d,4) for d in ds) and not (b==c and (b%2==0 or b<=35)):continue
        if b==c and a>71:continue
        yield Field(ds)
        if ds[:2]==(40,80):yield Field(ds,True)


def gdisc(K,U):
    """Discriminant of the lattice of multiples on the character spaces."""
    c0=gcd(*(x[1] for x in U))
    if K.cyclic:
        aa=[(v[2],v[3]) for v in U]
        c1=gcd(*(i*j+k*l for i,k in aa for j,l in aa),*(i*l-j*k for i,k in aa for j,l in aa))
        g=16*4*c0*4*c1
    else:
        g=16*4**3*c0*gcd(*(x[2] for x in U))*gcd(*(x[3] for x in U))
    assert g
    num=4**4*prod(K.diagonal)*g*g
    assert num%16**8==0
    return num//16**8

B=10**11


def radical(K,H):
    _,d,m,z=K.diagonal
    v=isqrt(d*H*H)
    if not K.cyclic:return H,v,isqrt(m*H*H),isqrt(z*H*H)
    r,s,t,h,l=cyclic_data(K.ds,K.alternate)
    # select floor with slack <2 by using higher precision
    assert s<5000
    v1=isqrt(d*(H*5000)**2)
    return H,v,isqrt((r*H*5000+s*v1)*H//5000),isqrt((r*H*5000-s*v1)*H//5000)


def evaluate(x,D):
    a,b,c,d=x
    return a*D[0]+b*D[1]+c*D[2]+d*D[3]


def shape(K,a,D):
    assert max(map(abs,a))<=a[0]
    # q_i/t on B grid to within 3
    r=tuple(evaluate(g,D)//(4*a[0]) for g in K.orbit(a))
    u=r[0]
    if min(r[1:])<u-6:return None
    j=min(range(1,4),key=lambda i:r[i])
    if sum(v<=r[j]+6 for v in r[1:])>1:
        orbit=K.orbit(a)
        for i in range(1,4):
            if K.sign(minus(orbit[i],orbit[j]))<0:j=i
    v=r[j]
    if v>14*B//1000+3:return None
    x=u+v
    y,z=sorted(r[g] for g in range(1,4) if g!=j)
    Z=z-y
    if y*75000<B-3*75000:return None
    invol=not K.cyclic or j==1
    # if j generator, require y = q_nongen largest
    if not invol and r[1]<z-6:return None
    if 5*(Z+6)<2*(B-x-6):return None
    # take coarse lower and upper t e.g. from Fourier sums
    tmin=B//4;tmax=3*B//4
    F=fourier_num(K,a)
    for g,b in zip(K.ds,F):
        if not b:continue
        tmax=min(tmax,isqrt((B*B*gcd(g,4)*2*a[0]*a[0])//(g*b))+1)
    if tmax<tmin:return None
    # q largest except m
    def upper(g,m,c):
        return isqrt(4*c*B*B//g)+1+4*m+2*(isqrt(7*m*B)+1)
    upper1=upper(max(K.ds), (B-z+6)*tmax//B+1, 1)
    upper2=upper(K.ds[j-1], (x+6)*tmax//B+1, 1 if invol else 2)
    Q=min(upper1,upper2)
    tmin=max(tmin,B-Q)
    tmax=min(tmax,(Q+B+2)//3)
    if tmax<tmin:return None
    if invol:
        if (Z+6)**2*(B*B+4*tmax*(B+tmax*(x+6)//B+1))<(B-x-6)**2*B**2:return None
    else:
        if (Z+6)*(B+2*tmax)<(B-x-6)*B:return None
    return tmin,tmax


def basic(K,R,C,S,c):
    D=radical(K,B)
    for w,n in rays(K,R,S,C):
        c['rays']+=1
        if n>R*C*S*S:continue
        a=K.adjugate(w)
        if a[0]<n:continue
        t=shape(K,a,D)
        if not t:continue
        m,M=t
        lo=max(1,(a[0]*B+4*n*M-1)//(4*n*M))
        hi=a[0]*B//(4*n*m)
        if lo>hi or n*lo**4>R*C*S*S: continue
        c['shape']+=1
        if any(K.sign(minus(w,g))<=0 for g in K.orbit(w)[1:]):continue
        if any(K.sign(minus(scale(ONE,C),scale(g,lo)))<0 for g in K.orbit(w)[1:]):continue
        if sum(K.sign(minus(scale(ONE,S),scale(g,lo)))<0 for g in K.orbit(w)[1:])>1:continue
        c['real']+=1
        U=galois_units(K,w,a,n)
        J=gdisc(K,U)
        if 16*J<8*w[0]*lo:continue
        c['gdisc']+=1
        L=hnf([ONE]+[y for v in U[1:] for y in K.orbit(v)])
        G=4**4*prod(K.diagonal)*prod(x[j] for j,x in enumerate(L))**2//16**8
        assert J%G==0
        if 16*G<8*w[0]*lo:continue
        c['hdisc']+=1
        L=hnf([ONE]+[K.mul(x,y) for x in L for y in L])
        G=4**4*prod(K.diagonal)*prod(x[j] for j,x in enumerate(L))**2//16**8
        if 16*G<8*w[0]*lo:continue
        c['fdisc']+=1
        yield w,n,a,U,lo,hi,L,G


def size(row):
    w,n,a,U,lo,hi,L,G=row
    return (16*isqrt(G)).bit_length()-(lo*w[0]).bit_length()


def dual(K,L):
    # basis vectors (b,c,d) of actual raw delta ENDING coords (no scale)
    # Tr(Y delta) = (b x d+c y e+d z f)/4
    # matrix C columns partial, 1,xyz HNF
    C=hnf([x[1:] for x in L])
    (a,b,c),(_,d,e),(_,__,f)=C
    v=((d*f,0,0),(-b*f,a*f,0),(b*e-c*d,-a*e,a*d))
    D=K.diagonal[1:]
    return [tuple(Q(4*z,a*d*f*m) for z,m in zip(row,D)) for row in v]


def exponent(K,row):
    w,n,a,U,lo,hi,L,G=row
    # exact exponent of integral conditions
    V=dual(K,L)
    O=integral_basis(K.ds,K.alternate)
    t=1
    for v in V:
        z=list(K.raw((0,)+v,w))
        for i,r in enumerate(O):
            f=z[i]/r[i]
            t=lcm(t,f.denominator)
            for j in range(i,4):z[j]-=f*r[j]
    return t


def multcoords(K,w):
    O=integral_basis(K.ds,K.alternate)
    A=[]
    for j in range(1,4):
        x=list(K.raw(w,tuple(int(i==j) for i in range(4))))
        u=[]
        for i,r in enumerate(O):
            f=Q(x[i],r[i])
            u.append(f)
            for k in range(i,4):x[k]-=f*r[k]
        A.append(tuple(u))
    return tuple(zip(*A))


def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]


def basis(K,row):
    """Cover admissible denominators by maximal divisors below hi."""
    w,n,a,U,lo,hi,L,G=row
    M=multcoords(K,w)
    C=[tuple(Q(x*d,4) for x,d in zip(r[1:],K.diagonal[1:])) for r in L]
    P=lcm(*(v.denominator for r in C+list(M) for v in r))
    cc=hnf([tuple(int(v*P) for v in r) for r in C])
    mm=[tuple(int(v*P) for v in r) for r in M]
    if size(row)<4:
        yield inv(cc,P),1,1
        return
    t=exponent(K,row)
    if t<=hi:
        yield inv(cc,P),1,1
        return
    A=gcd(t,w[0])
    primes=Counter(factors(A))+Counter(factors(t//A))
    tab=[1]
    for p,e in primes.items():
        base=tab[:]
        for j in range(1,e+1):
            m=p**j
            tab.extend(v*m for v in base if v*m<=hi)
    for b in tab:
        if any(b*p<=hi and t%(b*p)==0 for p in primes):continue
        B=hnf(cc+[scale(r,b) for r in mm])
        yield inv(B,P),b,t


def inv(C,T):
    (a,b,c),(_,d,e),(_,__,f)=C
    V=((d*f,0,0),(-b*f,a*f,0),(b*e-c*d,-a*e,a*d))
    den=a*d*f
    g=gcd(den,*(x*T for v in V for x in v))
    return [tuple(T*x//g for x in v) for v in V],den//g


def shorten(V,G):
    """Only integral transvections and exchanges, with a check on G."""
    k=1
    while k<3:
        a,b,c=G[0]
        if k==1:
            q=(2*b+a)//(2*a)
            j=0
        else:
            D=a*G[1][1]-b*b
            E=a*G[1][2]-b*c
            q=(2*E+D)//(2*D);j=1
            if not q:
                q=(2*c+a)//(2*a);j=0
        if q:
            V[k]=tuple(x-q*y for x,y in zip(V[k],V[j]))
            for i in range(3):G[k][i]-=q*G[j][i]
            for i in range(3):G[i][k]-=q*G[i][j]
            continue
        if (4*G[1][1]<3*a if k==1 else 4*(a*G[2][2]-c*c)<3*D):
            V[k],V[k-1]=V[k-1],V[k]
            G[k],G[k-1]=G[k-1],G[k]
            for v in G:v[k],v[k-1]=v[k-1],v[k]
            k=1
        else:k+=1
    return G


def sphere3(V,form,N):
    """Complete squares with integer coefficients, retaining one sign."""
    G=[[form(x,y) for y in V] for x in V]
    shorten(V,G)
    assert G==[[form(x,y) for y in V] for x in V]
    a,b,c=G[0]
    _,d,e=G[1];f=G[2][2]
    D=a*d-b*b;E=a*e-b*c
    F=f*D-e*E+c*(b*e-c*d)
    assert F>0 and D>0
    (A,B,C),(g,h,i),(j,k,l)=V
    for z in range(isqrt(N*D//F)+1):
        s=a*(N*D-F*z*z)
        r=isqrt(s)
        for y in range(-((r+E*z)//D) if z else 0,(r-E*z)//D+1):
            r=isqrt((s-(D*y+E*z)**2)//D)
            t=b*y+c*z
            for x in range(-((r+t)//a) if z or y else 1,(r-t)//a+1):
                yield A*x+g*y+j*z,B*x+h*y+k*z,C*x+i*y+l*z


def formdata(K,row):
    w,n,a,U,lo,hi,L,G=row
    # principal floor, W0 > w0/16
    R0=radical(K,10000)
    ell=(evaluate(w,R0)-6*w[0])*lo//160000
    assert ell>1
    r=radical(K,128*ell)[1:]
    u=(1000*a[0]+4*n*lo-1)//(4*n*lo)
    N0=128**2*u*u
    d,e,f=K.diagonal[1:]
    def form(x,y):
        return (d*x[0]*y[0]+e*x[1]*y[1]+f*x[2]*y[2])*4*128**2*10**6+u*u*dot(x,r)*dot(y,r)
    return r,form,31*N0//10


def firstalpha(K,row,c):
    """Find delta and a necessary multiple for the scale of E."""
    w,n,a,U,lo,hi,L,G=row
    r,form,N=formdata(K,row)
    M=multcoords(K,w)
    m=lcm(*(v.denominator for u in M for v in u))
    M=[tuple(int(x*m) for x in v) for v in M]
    d,e,f=K.diagonal[1:]
    c['cases']+=1
    # Y = alpha-1
    # Tr W delta² = (K.raw(W, K.raw(δ,δ)))[0]/(4*den²)
    # precompute 3x3
    Z=[tuple(int(i==j) for i in range(4)) for j in range(1,4)]
    F=[[K.raw(K.raw(w,x),y)[0] for x in Z] for y in Z]
    A,P,Q=F[0];_,C,R=F[1];D=F[2][2]
    seen=set()
    for (V,den),b,t in basis(K,row):
        c['lat']+=1
        for v in sphere3(V,form,N*den**2):
            c['pt']+=1
            if K.sign((0,)+v)>0:v=tuple(-x for x in v)
            x,y,z=v
            num=A*x*x+C*y*y+D*z*z+2*(P*x*y+Q*x*z+R*y*z)
            H=4*den**2
            q=H//gcd(H,num)
            if hi//q<(lo+q-1)//q:continue
            c['trace']+=1
            n0=den*m
            e0=n0//gcd(n0,*(dot(row1,v) for row1 in M))
            q=lcm(q,e0)
            if hi//q<(lo+q-1)//q:continue
            c['mult']+=1
            g=gcd(den,*v)
            key=(divide((0,)+v,g),den//g)
            if key in seen:continue
            seen.add(key)
            yield *key,q


def limits(K,row,v,den,q,c):
    """Require positive integral alpha and the norm of the ordinary dimension."""
    w,n,a,U,lo,hi,L,G=row
    if any(K.raw(v,u)[0]<0 for u in U):return
    c['positive']+=1
    for h in range((lo+q-1)//q*q,hi+1,q):
        e=scale(w,h)
        z=plus(ONE,divide(K.raw(e,v),den))
        assert K.integral(z) and K.sign(minus(ONE,z))>0
        if len(set(K.orbit(z)))<4 or K.sign(z)<=0 or any(K.sign(minus(y,z))<0 for y in K.orbit(z)[1:]):continue
        c['minimal']+=1
        N=K.elementary(z)[-1]//16**4
        if n*h**4%(N*K.disc) or n*h**4<5*N*K.disc:continue
        c['norm']+=1
        g=K.mul(K.adjugate(z),e)
        if any(x%N for x in g):continue
        D=divide(g,N)
        if not K.integral(D) or any(K.sign(minus(D,y))<=0 for y in K.orbit(D)[1:]):continue
        c['D']+=1
        yield (K.ds,e,z,D)


def complete(K,rows,c):
    for row in rows:
        for v,den,multiple in firstalpha(K,row,c):
            c['delta']+=1
            for ds,e,z,D in limits(K,row,v,den,multiple,c):
                assert ds[1]==ds[2] and not ds[1]%2
                def faithful(W):
                    a=K.adjugate(W)
                    n=K.elementary(W)[-1]//16**4
                    return Q(ds[1]*fourier_num(K,a)[1],32*n*n)
                Y=faithful(e)
                P=faithful(D)
                print('  faithful mode',ds,Y,P,flush=True)
                assert P>2 or Y>(2-P)**2


def run():
    c=Counter()
    for K in fields():
        c['fields']+=1
        complete(K,basic(K,10**183,2*10**20,10**5,c),c)
    print("Quartic trace dual",dict(sorted(c.items())))
    assert c['D']==2

if __name__=="__main__":
    run()
