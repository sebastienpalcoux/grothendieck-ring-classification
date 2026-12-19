"""Four pairs, quartic dimension field, positive indicator of the line."""
from quartic import (Q, gcd, prod, root, projection, conductors, square_root,
                     Field, rays, scale, minus, galois_units, Dimension,
                     fourier_num, divide, Counter, isqrt, cache, ONE, hnf,
                     sphere, integral_basis, lcm, combinations, plus, product)

HEIGHT=100**12


@cache
def lo(d,j):
    # r = q_0+q_j in the quotient trace.
    a,b=0,500000
    D=2*projection(d,j,1)
    while b-a>1:
        z=(a+b)//2
        r=Q(z,10**6)
        if D+3*r+2*root(3*r)<Q(3,2):a=z
        else:b=z
    return max(Q(a,10**6),Q(1,2)-projection(d,j,4))


@cache
def bounds(ds):
    m=(1,2,2) if ds[1]==ds[2] else (1,1,1)
    r=[lo(d,j) for d,j in zip(ds,m)]
    N=prod(ds)
    z=root(Q(4,N),3)
    for _ in range(5):
        w=tuple(max(x/2,x-z) for x in r)
        z=min(z,1/(N*prod(w)))
    return z,w


def test(ds):
    a,b,c=ds
    z,w=bounds(ds)
    U=sum(projection(d,1,1) for d in ds)
    if 2*U+6*z+4*root(3*z)<Q(3,2):return False
    if 2*sum(projection(d) for d in ds)+4*z<1:return False
    return True


def cost(ds):
    a,b,c=ds
    def h(d):
        return projection(d,1,1)*(3 if d%8==1 else 2)
    if b!=c:return h(a)+h(b)+h(c)
    if b==15:return Q(1,2)+Q(3,2)*projection(5,1,1)+2*projection(15,2,1)
    if b==17:return 7*projection(17,1,1)
    return h(a)+(6 if b%2 else 4)*projection(b,1,1)


def fields():
    for ds in conductors():
        assert cost(ds)<Q(48,25)
        if test(ds):
            yield Field(ds)
            if ds==(40,80,80):yield Field(ds,True)


def trace_one(K,w,n,limit):
    # Scale the primitive d-number uniquely by its reciprocal trace.
    adj=K.adjugate(w)
    r,m=divmod(adj[0],4*n)
    if m or not r:return
    N=n*r**4
    if N%2 or N>limit:return
    if N%K.disc or not square_root(N//K.disc):return
    if any(K.sign(minus(w,g))<0 for g in K.orbit(w)[1:]):return
    D=Dimension(K,scale(w,r),N)
    assert D.s==1
    if any(y.denominator!=1 for y in D.norm_lower()):return
    return D


def signed():
    count=Counter()
    for K in fields():
        count[K.cyclic]+=1
        for w,n in rays(K,HEIGHT,100,100):
            count['rays']+=1
            G=trace_one(K,w,n,HEIGHT)
            if not G:continue
            if any(d*x>4*gcd(d,4) for d,x in zip(K.ds,G.squares)):continue
            count['G']+=1
            yield G
    print("Signed quartic orders at four pairs",count[False],count[True],count['rays'],count['G'])



def ordinary(K,limit):
    for w,n in rays(K,limit,min(5000,limit),min(5000,limit)):
        if len(set(K.orbit(w)))<4 or n>limit:continue
        D=trace_one(K,w,n,limit)
        if not D:continue
        if any(d*x>4*gcd(d,2) for d,x in zip(K.ds,D.squares)):continue
        yield D


def match(D,E):
    K=D.K
    if E.n%D.n:return False
    if D.w==E.w:
        return all(d*x<=4 for d,x in zip(K.ds,D.squares))
    if any(d*(2*x+y)>16 for d,x,y in zip(K.ds,D.squares,E.squares)):return False
    if K.sign(minus(D.w,E.w))<=0:return False
    a=K.mul(E.w,D.adj)
    if any(x%D.n for x in a):return False
    a=divide(a,D.n)
    if not K.integral(a) or any(K.sign(minus(b,a))<=0 for b in K.orbit(a)[1:]):return False
    return all(E.trace(b).denominator==1 for b in K.orbit(a))


def basis(D,signed=False):
    K=D.K
    def form(x,y):return D.trace(K.mul(x,y))
    G=list(integral_basis(K.ds))
    for u in D.units:
        y=[form(x,u) for x in G]
        m=lcm(*(a.denominator for a in y))
        H=hnf([(int(a*m)%m,*x) for x,a in zip(G,y)]+[(m,0,0,0,0)])
        G=[x[1:] for x in H[1:]]
        assert len(G)==4
    V=[x for x in sphere(G,form) if not D.trace(x) and
       K.sign(x if signed else minus(x,ONE))>0]
    for B in combinations(V,3):
        if any(form(x,y) for x,y in combinations(B,2)):continue
        C=tuple(form(K.mul(x,y),z) for i,x in enumerate(B)
                for j,y in enumerate(B[i:],i) for z in B[j:])
        if any(x%1 or (not signed and x<0) for x in C):continue
        yield B,tuple(map(int,C))


def rotations(D,E,B):
    K=E.K
    def sq(v):
        return tuple(Q(d*y,32*E.n**2) for d,y in zip(K.ds,fourier_num(K,v)))
    for e in product((-1,0,1),repeat=3):
        u=ONE
        for x,r in zip(B,e):u=plus(u,scale(x,r))
        y=K.mul(E.adj,u)
        if D.w==E.w:
            if any(a>(4 if d%2==0 else 1) for d,a in zip(K.ds,sq(y))):continue
            if any(d%2==0 and ((x+z)>4 or (4-x-z)**2<4*x*z)
                   for x,z,d in zip(sq(E.adj),sq(y),K.ds)):continue
            if any(a>(4 if (d%2==0 or d%8==5) else 9)
                   for d,a in zip(K.ds,sq(plus(E.adj,y)))):continue
        else:
            v=sq(plus(E.adj,scale(y,2)))
            if any(d%8==5 and z>16*(1-d*p/4)**2
                   for d,z,p in zip(K.ds,v,D.squares)):continue
            L=[4-(d*p/2 if d%2==0 else 0) for d,p in zip(K.ds,D.squares)]
            if any(a+4*b>t*t or (t*t-a-4*b)**2<16*a*b
                   for a,b,t in zip(sq(E.adj),sq(y),L)):continue
        yield e


def results():
    T={}
    for E in signed():T.setdefault(E.K.ds,[]).append(E)
    cnt=Counter()
    for ds,grp in sorted(T.items()):
        K=grp[0].K
        objs=list(ordinary(K,max(x.n for x in grp)))
        cnt['ordinary']+=len(objs)
        for D,E in product(objs,grp):
            if not match(D,E): continue
            cnt['unequal' if D.w!=E.w else 'equal']+=1
            for B,C in basis(E,D.w!=E.w):
                cnt['bases']+=1
                signs=tuple(rotations(D,E,B))
                if signs:
                    yield ds,D.w,E.w,C,signs
    print('Free quartic, positive indicator',sorted(cnt.items()))



def signs14():
    from itertools import combinations_with_replacement as comb
    for d,f,g,h,i,j in product((-1,1),(-2,0,2),(-1,1),*([(-2,0,2)]*3)):
        t=(1,1,0,d,1,f,g,h,i,j)
        data=dict(zip(comb((1,2,3),3),t))
        def M(x,y,z):
            if not x:return int(y==z)
            if not y:return int(x==z)
            if not z:return int(x==y)
            return data[tuple(sorted((x,y,z)))]
        def dot(x,y,z,w):return sum(M(x,y,k)*M(z,w,k) for k in range(4))
        if all(dot(x,y,z,w)==dot(x,z,y,w) for x,y,z,w in product((1,2,3),repeat=4)):
            yield t


def run():
    tables=sorted(results())
    assert len(tables)==7
    for ds,D,E,C,signs in tables:
        assert D==E
        print('Four pairs',ds,'16F',D,'tensor',' '.join(map(str,C)),'means',signs)
    A=list(signs14())
    assert A==[(1,1,0,1,1,0,1,0,0,0),(1,1,0,1,1,2,1,2,2,2)]
    print('Cyclic sixteen signs',A)


if __name__=="__main__":
    run()
