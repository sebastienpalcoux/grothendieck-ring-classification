"""Positive projection of dimension orbits for two fixed simples, degree four."""
from quartic import (Q, gcd, prod, root, projection, conductors, square_root,
                     Field, rays, scale, minus, galois_units, scale_gcd, Dimension,
                     fourier_num, divide, Counter, isqrt, cache)

HEIGHT = 10**64

@cache
def rbound(d,m):
    # lower bound for q0+qj
    v = 2*projection(d,m,1)
    lo,hi=0,100000
    while hi>lo+1:
        u=(lo+hi)//2
        z=Q(u,10**6)
        if v+6*z+2*root(6*z) < 1:
            lo=u
        else:
            hi=u
    return Q(lo,10**6)


def field_bounds(ds):
    """Lower bounds for q_j, upper bounds for p_0,q_0."""
    a,b,c=ds
    f=5 if b==c and a%40==0 else 8
    s=Q(1,2)-Q(1,f)
    N=2*f*prod(ds)
    z=root(4/(s*N),3)
    m=[1,2,2] if b==c else [1,1,1]
    lower=[max((s-projection(d,j,4))/2,rbound(d,j))
           for d,j in zip(ds,m)]
    for _ in range(4):
        w=[max(y/2,y-z) for y in lower]
        z=min(z,1/(N*prod(w)))
    return s,z,w


def field_test(ds):
    a,b,c=ds
    s,z,w=field_bounds(ds)
    p=[projection(d) for d in ds]
    if 4*z+sum(p)<s or 2*sum(projection(d,1,1) for d in ds)+12*z+4*root(6*z)<1:
        return False
    pos = (4*z+sum(projection(d,1,1) for d in ds)>=s and
           3*sum(projection(d,1,1) for d in ds)+16*z+4*root(6*z)>=1+s)
    if a==13 and b==c:
        pos &= (2*projection(a,1,1)+2*projection(b,5,1)+16*z+4*root(6*z)>=1+s)
    if pos:
        return True
    for i in range(1 if b==c else 3):
        other=[j for j in range(3) if i!=j]
        j,k=other
        y=(p[j]+p[k])/2
        if b==c:
            M=(p[0]+projection(b,2))/2
        else:
            M=(p[i]+max(p[j],p[k]))/2
        if y*M*root(Q(ds[i],ds[j]*ds[k]))<w[i]*min(w[j],w[k]):
            return False
    return True

def scales(K,w,n,signed=True):
    if n>HEIGHT:
        return
    adj=K.adjugate(w)
    if 5*adj[0]<6*n:
        return
    O=K.orbit(w)
    if any(K.sign(minus(w,g))<0 for g in O[1:]):
        return
    lo,hi=adj[0]//(2*n)+1,5*adj[0]//(6*n)
    if hi<lo:
        return
    hi=min(hi,isqrt(isqrt(HEIGHT//n)))
    if hi<lo:
        return
    if len(set(O))<4:
        H=range(lo,min(hi,5000)+1)
    else:
        units=galois_units(K,w,adj,n)
        C=0
        for j in K.axes:
            z=scale_gcd(K,scale(adj,2),n,units,j)
            if not z:
                return
            C=gcd(C,z)
        if hi<=C//lo:
            H=(h for h in range(lo,hi+1) if C%h==0)
        else:
            H=(C//k for k in range((C+hi-1)//hi,C//lo+1) if C%k==0)
    for m in H:
        h=Q(4*n*m,2*n*m-adj[0])
        if h.denominator>1 or h in (6,7):
            continue
        h=int(h)
        N=n*m**4
        v,r=divmod(N,2*h*K.disc)
        if r or not square_root(v):
            continue
        v=scale(w,m)
        if signed and (any(x%h for x in v) or not K.integral(divide(v,h))):
            continue
        E=Dimension(K,v,N)
        if any(d*y>gcd(d,4 if signed else 2) for d,y in zip(K.ds,E.squares)):
            continue
        if any((2*x).denominator>1 for x in E.norm_lower()):
            continue
        yield h,E


def fields():
    for ds in conductors():
        if field_test(ds):
            yield Field(ds)
            if ds==(40,80,80):
                yield Field(ds,True)


def finite():
    count=Counter()
    small,large=1000,5000
    for K in fields():
        count[K.cyclic]+=1
        for w,n in rays(K,HEIGHT,small,large if 5 in K.ds else small):
            count['rays']+=1
            for h,E in scales(K,w,n):
                count['scales']+=1
                yield h,E
    print('Quartic positive projection, fields, rays and scales:',
          count[False],count[True],count['rays'],count['scales'])

def ordinary(K,limit):
    for w,n in rays(K,limit,min(limit,1250000),min(limit,1250000)):
        if len(set(K.orbit(w)))<4 or n>limit:
            continue
        for f,D in scales(K,w,n,False):
            if D.n<=limit:
                yield f,D


def match(h,E,f,D):
    K=D.K
    if h%f or E.n%D.n or any(d*(2*x+y)>4
            for d,x,y in zip(K.ds,D.squares,E.squares)):
        return False
    if D.w==E.w:
        return all(d*x<=1 for d,x in zip(K.ds,D.squares))
    if K.sign(minus(D.w,E.w))<=0:
        return False
    alpha=K.mul(E.w,D.adj)
    if any(x%D.n for x in alpha):
        return False
    alpha=divide(alpha,D.n)
    if not K.integral(alpha) or any(K.sign(minus(a,alpha))<=0 for a in K.orbit(alpha)[1:]):
        return False
    return all((2*(E.trace(v)-D.s)).denominator==1 for v in K.orbit(alpha))

from quartic import ONE, hnf, sphere, integral_basis, lcm, combinations

def projected(D,f,signed=False):
    K=D.K
    def mul(x,y):
        return (*K.mul(x[:4],y[:4]),x[-1]*y[-1])

    def form(x,y):
        z=mul(x,y)
        return D.trace(z[:4])+Q(z[-1],f)

    I=(*ONE,1)
    G=[(*b,0) for b in integral_basis(K.ds)]+[(0,0,0,0,1)]
    for u in D.units:
        y=[2*form(x,(*u,1)) for x in G]
        m=lcm(*(a.denominator for a in y))
        H=hnf([(int(a*m)%m,*x) for x,a in zip(G,y)]+[(m,0,0,0,0,0)])
        G=[x[1:] for x in H[1:]]
        assert len(G)==5

    def objects(n):
        for x in sphere(G[:],lambda x,y:n*form(x,y)):
            if form(x,I) or K.sign(x[:4] if signed else minus(x[:4],ONE))<=0:
                continue
            if n==1:
                v=K.mul(x[:4],x[:4])
                if any(z%2 for z in v) or not K.integral(divide(v,2)):
                    continue
            yield x

    P=list(objects(2))
    X=list(objects(1))
    for p,q in combinations(P,2):
        if form(p,q):
            continue
        for x,y in combinations(X,2):
            if form(x,y) or any(form(u,v) for u in (p,q) for v in (x,y)):
                continue
            B=[I,p,q,x,y]
            if any((v<0 and not signed) or v.denominator>1 for i,a in enumerate(B)
                   for j,b in enumerate(B[:i+1]) for k,c in enumerate(B[:j+1])
                   for v in (form(mul(a,b),c)*(2 if i<3 else 1),)):
                continue
            yield p,q,x,y

from quartic import plus, product

def signs(D,f,B,ordinary=None):
    K=D.K
    p=D.adj
    for i,j,k,l in product((-2,0,2),(-2,0,2),(-1,1),(-1,1)):
        u=[2*16,0,0,0,2]
        for v,r in zip(B,(i,j,k,l)):
            u=[x+r*y for x,y in zip(u,v)]
        if u[-1]<0 or 5*u[-1]>2*f:
            continue
        z=K.mul(p,u[:4])
        def sq(v):
            return [Q(d*t,32*D.n**2) for d,t in zip(K.ds,fourier_num(K,v))]
        P=sq(p)
        Y=sq(z)
        if ordinary:
            A=[2-(d*v if d%2==0 else 0) for d,v in zip(K.ds,ordinary.squares)]
            if any(v+w>a*a or (a*a-v-w)**2<4*v*w for v,w,a in zip(P,Y,A)):
                continue
            if any(d==5 and r>4*(1-5*t)**2 for d,r,t in zip(K.ds,sq(plus(p,z)),ordinary.squares)):
                continue
            yield i,j,k,l
            continue
        if any(d%2 and x>1 for d,x in zip(K.ds,Y)):
            continue
        if any(d%2==0 and (4*v+w>4 or (4-4*v-w)**2<16*v*w)
               for d,v,w in zip(K.ds,P,Y)):
            continue
        if any(d==5 and r>Q(9,4) for d,r in zip(K.ds,sq(plus(p,z)))):
            continue
        yield i,j,k,l

def bounded():
    z={}
    for h,E in finite():
        z.setdefault((E.K.ds,E.K.alternate),[]).append((h,E))
    count=Counter()
    for (ds,alt),values in z.items():
        K=Field(ds,alt)
        pairs=list(ordinary(K,max(E.n for h,E in values)))
        for h,E in values:
            for f,D in pairs:
                if not match(h,E,f,D):
                    continue
                s=E.w!=D.w
                count['different' if s else 'equal']+=1
                for B in projected(E,h,s):
                    count['frames']+=1
                    for sign in signs(E,h,B,D if s else None):
                        count['positive signs']+=1
                        assert not s and f==8 and ds==(5,8,40)
                        assert K.sign(minus(D.w,scale(ONE,10**10)))>0
    print('Quartic pairs (equal, unequal), projected bases:',
          count['equal'],count['different'],count['frames'])
    print('Quartic bounded survivors (positive, D > 10^10):',count['positive signs'])

def run():
    bounded()


if __name__=='__main__':
    run()
