"""Quartic scales and complementary spectra. Coordinate signs use the
quadratic norm of the difference. Take gcds of 64 products per axis.
The ray inputs in this stage are the wider set from the manuscript,
independently checked for coverage in quartic_rays.
"""
from quartic_rays import *
from fractions import Fraction as Q
from math import lcm
from itertools import combinations_with_replacement
from typing import NamedTuple

ONE=(16,0,0,0)
H=10**93
def times(w,t):
    return tuple(x*t for x in w)
def neg(x,y):
    return tuple(a-b for a,b in zip(x,y))
def sign(K,z):
    a,b,c,d=z
    A=signQ(a,b,K.d)
    if not (c or d):return A
    if K.cyc:B=signR(K,z)
    else:B=signQ(K.diag[2]*c,d*K.z//K.d,K.d)
    if not A or A==B:return B
    x,y,r,s=K.mul(z,conj(z))
    assert not r and not s
    return A*signQ(x,y,K.d)
def integral(K,w):
    # Newton identities for the characteristic coefficients.
    p=ONE
    e=[1]
    t=[]
    for i in range(1,5):
        p=K.mul(p,w)
        t.append((1 if i%2 else -1)*4*p[0])
        v,r=divmod(sum(a*b for a,b in zip(t,e[::-1])),16*i)
        if r or v%16**i:return False
        e.append(v)
    return True
def axes(K):return (1,) if K.cyc else (1,2,3)
def co(K,w):return div(adj(K,w),256)
def powers(K,units):
    states=[(ONE,(0,0,0))]
    for i,u in enumerate(units,1):
        next_states=list(states)
        for v,exps in states:
            for j in range(1,4):
                v=mult16(K,v,u)
                next_states.append((v,(*exps[:i-1],j,*exps[i:])))
        states=next_states
    return states
def galois(K,w,a,n):return tuple(div(K.mul(w,x),16*n) for x in K.orbit(a)[1:])
def fourier(K,a):
    x,y,z=a[1:]
    d,e,f=K.diag[1:]
    if K.cyc:return 2*d*x*x,e*(y*y+z*z),e*(y*y+z*z)
    return 2*d*x*x,2*e*y*y,2*f*z*z
def exact(K,w,n):
    if n>H:return
    D=prod(K.ds)
    a=co(K,w)
    lo=a[0]//(4*n)+1
    hi=min(isqrt(isqrt(H//n)),(2*a[0])//(3*n))
    if lo>hi:return
    costs=fourier(K,a)
    # A single integer lower limit on h from the three inequalities.
    for d,x in zip(K.ds,costs):
        den=32*gcd(2,d)*n*n
        if d*x:lo=max(lo,isqrt((d*x-1)//den)+1)
    if lo>hi:return
    for i,z in enumerate(K.orbit(w)[1:],1):
        if sign(K,neg(w,z))<=0:return
        if not K.cyc and not K.mul(w,z)[i]:return
    u=galois(K,w,a,n)
    orbit=K.orbit(a)
    C=defaultdict(list)
    # Include both pairs in each dot product with an exponent sum from
    # 0 to 9. If 4*n does not divide even one first coordinate, no scale.
    prods=powers(K,u)
    prods.sort(key=lambda z:sum(z[1]))
    for j in axes(K):
        p,q=[r for r in range(1,4) if r!=j]
        v=(neg(orbit[j],a),neg(orbit[p],orbit[q]))
        t=0
        for X,_ in prods:
            t=gcd(t,*(K.mul(X,y)[0] for y in v))
            if t and (t%(64*n) or t<64*n*lo):break
        else:
            assert t>0
            t//=64*n
            hi1=min(t,hi)
            if hi1<lo: continue
            for k in range(1,min(hi1,t//lo)+1):
                h,r=divmod(t,k)
                if r:continue
                if hi1<=t//lo:h=k
                if not lo<=h<=hi1: continue
                if n*h**4%(D) or n*h**4<4*D:continue
                C[h].append(j)
    for h,js in C.items():
        if 5*a[0]>=8*n*h and tuple(js)==axes(K):js.append(0)
        yield times(w,h),n*h**4,tuple(js)
def dimensions():
    count=Counter()
    for ds in fields():
        K=Model(ds)
        G=original.Field(ds)
        for w,n in original.rays(G,H,500,10**6 if ds[0]<=12 else 500,True):
            ours=set(exact(K,w,n))
            paper={(D.w,D.n,tuple(J)):D for D,J in target.ordinary_scales(G,w,n)}
            assert set(paper)==ours,(ds,w,n,paper,ours)
            count[K.cyc]+=len(ours)
            for (x,m,js),D in paper.items():yield K,x,m,js,D
    print('Ordinary scales',dict(count))
    assert count=={False:1041,True:103}
def support(x,n):
    return (pow(n,x.bit_length(),x)==0)
def smooth(n,m):
    pows=[]
    for p,_ in factor(m):
        R=[1]
        while n%p==0:
            R.append(p*R[-1])
            n//=p
        if len(R)>1:pows.append(R)
    for v in product(*pows):yield prod(v)
def scale(D):
    K,x,n=D
    return Q(co(K,x)[0],4*n)
def projection(D):
    K,x,n=D
    return tuple(Q(v,32*n*n) for v in fourier(K,co(K,x)))
def cond(D):
    K,w,n=D
    a=co(K,w)
    return lambda v:Q(K.mul(a,v)[0],64*n)
def rational(D):
    K,w,n=D
    y=1-scale(D)
    for g in range(4,3//y+1):
        if y*g<=1 or not support(g,n):continue
        z=y-Q(1,g)
        # No congruence pruning. Bound by 2/(y-1/g).
        for h in range(max(g,1//z+1),2//z+1):
            k=(z.denominator*h)
            k,t=divmod(k,z.numerator*h-z.denominator)
            if not t and support(h*k,n) and (g,h,k)!=(4,4,16):yield g,h,k
def mixed(D,j,cap,signed=False):
    K,w,n=D
    d=K.ds[j-1]
    a,b=(1-scale(D)).as_integer_ratio()
    p0=projection(D)[j-1]
    for x,r,u,v,m in quadratic(d,cap,1):
        if v<=0 or n%m:continue
        # Solve (ag-b)(amk-bu) = ub^2 using the *second* factor.
        # It is supported on n by the original reciprocal equation.
        for y in smooth(u*b*b,n):
            k,t=divmod(y+b*u,a*m)
            if t or not support(k,n): continue
            L,M=k*u,k*k*m
            if L<2*d or L>2*cap or L%d:continue
            g,t=divmod(u*b*b//y+b,a)
            if t or not 4<=g<=cap or not support(g,n):continue
            if not signed and g<10 and 2*L==M:continue
            q,r=divmod(n*g*M,prod(K.ds)*d)
            if r or isqrt(q)**2!=q:continue
            extra=2*Q(L*L-4*M,M*M)
            if d*(p0+extra)>gcd(d,4 if signed else 2):continue
            assert Q(1,g)+Q(L,M)+scale(D)==1
            yield g,d,L,M,x
def moments(D,row):
    K,w,n=D
    A=co(K,w)
    units=galois(K,w,A,n)
    if len(row)==5:
        g,d,L,M,x=row
        j=K.ds.index(d)
        u=isqrt((L*L-4*M)//d)
        v=isqrt((x*x-4)//d)
        assert d*u*u==L*L-4*M and d*v*v==x*x-4
        p,q=2,0
        costs={}
        for l in range(7):
            costs[l]=Q(1,g)+Q(L*p-d*u*q,2*M)
            p,q=div((x*p+d*v*q,v*p+x*q),2)
        def complement(E):return costs[sum(E)-E[j]]
    else:
        mass=1-scale(D)
        def complement(E):return mass
    tr=cond(D)
    for z,E in powers(K,units):
        v=tr(z)+complement(E)
        if v<1 or v.denominator!=1:return False
    return True
def spec(D,js,paper,tot):
    K,w,n=D
    for j in js:
        cap=w[0]//4
        ours=set(mixed(D,j,cap) if j else rational(D))
        ref=set(target.mixed(paper,j,cap) if j else target.rational(paper))
        assert ours==ref,(K.ds,w,j,ours-ref,ref-ours)
        tot[K.cyc,'mixed' if j else 'rational','raw']+=len(ours)
        for fs in sorted(ours):
            valid=moments(D,fs)
            r=target.Pair(*fs) if j else fs
            assert valid==target.moment_test(paper,r)
            if valid:
                tot[K.cyc,'mixed' if j else 'rational','kept']+=1
                yield fs
def signed(D):
    K,w,n=D
    cap=w[0]//4
    a=co(K,w)
    for v,m in original.rays(original.Field(K.ds),cap,cap,cap):
        if not support(m,n):continue
        if any(sign(K,neg(v,g))<0 for g in K.orbit(v)[1:]):continue
        b=co(K,v)
        for h in range(b[0]//(4*m)+1,min(16*cap//v[0],b[0]//m)+1):
            p=m*h**4
            if p%n or not support(h,n):continue
            z=times(v,h)
            if sign(K,neg(w,z))<=0:continue
            num=K.mul(z,a)
            if any(t%(16*n) for t in num):continue
            alpha=div(num,16*n)
            if not integral(K,alpha):continue
            if any(sign(K,neg(g,alpha))<=0 for g in K.orbit(alpha)[1:]):continue
            yield z,p,alpha
def lower(D,fs):
    K,w,n=D
    a=co(K,w)
    tr=cond(D)
    out=[tr(mult16(K,u,u))+1-scale(D) for u in galois(K,w,a,n)]
    pr=list(projection(D))
    if len(fs)==5:
        g,d,L,M,x=fs
        j=K.ds.index(d)
        pr[j]+=2*Q(L*L-4*M,M*M)
        for i in range(3):
            if i!=j:out[i]+=Q(L*(x-2),M)
    return pr,out
def signed_spec(D,fs,paper):
    K,w,n=D
    cap=w[0]//4
    sc=Counter()
    compare(K.ds,cap,cap,cap,False,sc)
    print('Signed ray counts',K.ds,dict(sc))
    P,O=lower(D,fs)
    s=scale(D)
    def limits(pr):
        return all((a+2*b)*d<=4 and a*d<=gcd(4,d) for d,a,b in zip(K.ds,pr,P))
    states=set(signed(D))
    assert states=={(E.w,E.n,alpha) for E,alpha in target.signed_dimensions(paper)}
    ax=0
    res=[]
    for z,p,alpha in sorted(states):
        E=K,z,p
        T,L=lower(E,())
        if not limits(T) or any(b>a for a,b in zip(O,L)):continue
        tr=cond(E)
        rel=[(a-b)%4==0 and (tr(y)-s)%1==0
           for a,b,y in zip(O,L,K.orbit(alpha)[1:])]
        assert scale(E)<s or not all(rel)
        for j in axes(K):
            if not rel[j-1]:continue
            ax+=1
            for row in mixed(E,j,cap,True):
                pr,ns=lower(E,row)
                if not limits(pr) or any(b>a or (a-b)%4 for a,b in zip(O,ns)): continue
                if moments(E,row):res.append((z,p,row))
    print('Signed dimensions, axes, spectra',K.ds,len(states),ax,len(res))
    assert (len(states),ax,len(res))==((50,3,0) if K.cyc else (172,11,1))
    assert set(res)=={(E.w,E.n,row) for E,row in target.signed_spectra(paper,
      target.Pair(*fs) if len(fs)==5 else fs,Counter())}
    return res
def check():
    tot=Counter()
    for K,x,n,js,D in dimensions():
        for row in spec((K,x,n),js,D,tot):pass
    print('Ordinary spectra',dict(tot))
    assert [tot[c,e,'kept'] for c in (False,True) for e in ('rational','mixed')]==[130,33,40,20]
    for ds,w,n,fs in [
        ((8,12,24),(526848,186240,152064,107520),21233664,(4,8,48,288,6)),
        ((5,40,40),(423680,189440,113920,70400),40960000,(5,8,8))]:
        signed_spec((Model(ds),w,n),fs,target.Dimension(original.Field(ds),w,n))
if __name__=='__main__':check()
