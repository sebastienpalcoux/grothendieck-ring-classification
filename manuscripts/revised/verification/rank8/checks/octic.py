"""Fields in full degree with even norm. Upper losses and lower masses
are integers in units of 10^-12. The periods, rays and tensor information
are not inputs to field generation.
"""

from functools import lru_cache
from itertools import product, combinations
from math import gcd, lcm, isqrt, prod

from integral import divisors, factors

R = 10**12
ROOT2 = isqrt(2*R*R)


def up(x,y):
    return -(-x//y)


@lru_cache(None)
def rootinv(d):
    return isqrt(R*R//d)+1


def fundamental(a):
    return a if a%4==1 else 4*a


def sf(a):
    return a if a%4 else a//4


def times(a,b):
    return fundamental(sf(a)*sf(b)//gcd(sf(a),sf(b))**2)


def possible(ds):
    z = R-sum(rootinv(d) for d in ds)
    return z<=0 or prod(ds)*z**8 <= (8*R)**8


QUAD = [fundamental(d) for d in range(2,1024)
        if all(v==1 for p,v in factors(d)) and fundamental(d)<1024]
QUAD.sort()


@lru_cache(None)
def log2(p):
    """Index of 2 at a fixed primitive root, reduced modulo eight."""
    a = next(x for x in range(2,p) if
             all(pow(x,(p-1)//q,p)!=1 for q,v in factors(p-1)))
    c = 1
    for j in range(p-1):
        if c==2:
            return j%8
        c = c*a%p
    raise AssertionError(p)


def data(A):
    # Keys 2 and 0 record 5 and -1 on the dyadic factor.
    s = ((32//gcd(A[2],8)) if A.get(2) else 4 if A.get(0) else 1)
    d = s*prod(p for p in A if p>2)
    phase = 0 if s>1 else sum(x*log2(p) for p,x in A.items())%8
    return d,phase


def mult(A,B,k=1):
    return {p:x for p in A.keys()|B.keys()
            if (x:=(A.get(p,0)+k*B.get(p,0))%8)}


def quadratic(d):
    A = {p:4 for p,v in factors(d) if p>2}
    if d%8==0:
        A[2] = 4
    if (d//(d & -d))%4==3:
        A[0] = 4
    assert data(A)[0]==d
    return A


def cyclic(n):
    for d in range(1,1024):
        t = (d & -d).bit_length()-1
        if t==1 or t>2+(n.bit_length()-1):
            continue
        fac = factors(d>>t)
        if any(v>1 for p,v in fac):
            continue
        keys = [p for p,v in fac]
        choices = [range(8//gcd(n,p-1),8,8//gcd(n,p-1)) for p in keys]
        if t>=3:
            keys.append(2)
            step = 8//(1<<(t-2))
            choices.append(range(step,8,2*step))
        for exps in product(*choices):
            if gcd(8,*exps)!=8//n:
                continue
            # Divide out the choice of a generator.
            if next(x for x in exps if gcd(8,x)==8//n)!=8//n:
                continue
            A = dict(zip(keys,exps))
            parity = sum((p-1)*x//8 for p,x in A.items() if p>2)%2
            if t==0 and parity or t==2 and not parity:
                continue
            if parity:
                A[0] = 4
            assert data(A)[0]==d
            yield A


def conductors():
    for A in cyclic(8):
        yield 8,tuple(data(mult({},A,i)) for i in range(1,8))

    quarts = [(A,data(mult({},A,2))[0],data(A)[0]) for A in cyclic(4)]
    for A,a,c in quarts:
        if not possible([a,5,8]+[c]*4):
            continue
        bs = set(QUAD)
        for T,h,d in quarts:
            if h==a and d>=c:
                s = data(mult(A,T))[0]
                if s not in (1,a):
                    bs.update((s,times(a,s)))
        for b in sorted(bs):
            if b==a or b>times(a,b):
                continue
            if not possible([a,b,times(a,b)]+[c]*4):
                continue
            B = quadratic(b)
            ds = tuple(data(mult(mult({},A,i),B,j)) for i,j in ids(4)[1:])
            if ds[1][0]<=ds[2][0]:
                yield 4,ds

    for i,a in enumerate(QUAD):
        if not possible([a]*7):
            break
        for j,b in enumerate(QUAD[i+1:],i+1):
            if not possible([a]+[b]*6):
                break
            t = times(a,b)
            if t<b:
                continue
            for c in QUAD[j+1:]:
                if not possible([a,b,t]+[c]*4):
                    break
                h,k,l = [times(c,x) for x in (a,b,t)]
                if c>=min(h,k,l):
                    continue
                yield 2,tuple((d,4 if d%8==5 else 0)
                              for d in (c,b,k,a,h,t,l))


@lru_cache(None)
def orders(n):
    return {8:(8,),4:(4,2),2:(2,2,2)}[n]


@lru_cache(None)
def ids(n):
    return tuple(product(*(range(j) for j in orders(n))))


def power(n,x,y):
    return sum((8//s)*a*b for s,a,b in zip(orders(n),x,y))%8


def modulus(seq):
    a = b = 0
    for i,j in product(seq,repeat=2):
        k = (i-j)%8
        a += (2,0,0,0,-2,0,0,0)[k]
        b += (0,1,0,-1,0,-1,0,1)[k]
    # |sum|^2 = (a+b sqrt(2))/2.
    if a==b==0:
        return 0
    return isqrt(((a*R+b*(ROOT2+(b>0)))*R)//2)+1


@lru_cache(None)
def subsets(n,j):
    group = ids(n)
    rows = set()
    for I in combinations(range(1,8),j-1):
        rows.add(tuple(modulus([0]+[power(n,group[i],y) for i in I])
                       for y in group[1:]))
    return tuple(sorted(v for v in rows if all(
        v==w or any(x>y for x,y in zip(v,w)) for w in rows)))


def phi(u,v,w):
    return u+v if u>=2*(w-v) else w+up(u*u,4*(w-v))


def modphase(b,c,t):
    # |b + zeta_8^t c|, same positive scale on input and output.
    a = (2*R,ROOT2+1,0,-ROOT2,-2*R,-ROOT2,0,ROOT2+1)[t]
    return isqrt(b*b+c*c+up(a*b*c,R))+1


@lru_cache(None)
def loss(e,t,r,j,a,b,c,positive):
    """Upper bound for the numerator of the mode estimate."""
    if positive:
        if e:
            return max(r*b,2*r*c)
        return max(modphase(r*b,r*c,t),
                   up(modphase(r*b,2*r*c,(t+4)%8),2),r*c)
    if e:
        return phi((ROOT2+1)*j*a,0,2*r*max(b,c))
    return phi(j*a*R,modphase(b*r,c*r,t),
               max(modphase(b*r,c*r,(t+4)%8),c*r))


def triples(positive):
    for a,b,c in product(range(1 if positive else 7),range(7),range(7)):
        if gcd(a,b,c)==1 and a+b+c<=8:
            yield a,b,c


def quadratic_lower(k,c,t):
    """Round down the solution of k x + c sqrt(7x) = t/R."""
    if t<=0 or not k:
        return 0
    if not c:
        return t//k
    h = 7*c*c*R
    return (2*k*t+h-isqrt(h*(h+4*k*t))-1)//(2*k*k)


def estimates(n,ds,j,positive=False):
    for a,b,c in triples(positive):
        cost = max(sum(loss(d%2==0,t,r,j,a,b,c,positive)*rootinv(d)
                       for (d,t),r in zip(ds,row))
                   for row in subsets(n,j))
        t = (R*R*j*(a+b+c)-cost)//(8*R)
        if t>0:
            yield (t,j*a,b+c,c,quadratic_lower(a+b+c,c,t))


def product_test(s,t=0):
    r = 0
    m = 1
    for v in s:
        y = max(r+t,v)
        m *= y-r
        r = y
    return m*(R-r) if r+t<=R else R**8+1


def index_bound(n,ds,positive=False):
    """Returns None when no finite index bound results."""
    delta = prod(d for d,t in ds)
    l = 1 if delta%2==0 else 16
    if not possible([d for d,t in ds]):
        return 0
    # First pass using just the single position and the coefficients of q.
    sing = list(estimates(n,ds,1,positive))
    v = max((x[-1] for x in sing),default=0)
    s = []
    for j in range(1,8):
        u = min((j*R*R-sum(z*rootinv(d)*(1 if positive or d%2 else 2)
                            for z,(d,t) in zip(row,ds)))//(8*R)
                for row in subsets(n,j))
        s.append(max((s[-1] if s else 0)+v,u))
    if product_test(s)*delta*l*l>R**8:
        return 0
    table = [sing]+[list(estimates(n,ds,j,positive)) for j in range(2,8)]
    cap = R//8+1
    for iteration in range(4):
        s = []
        for j,items in enumerate(table,1):
            x = max((max(base,quadratic_lower(b,c,t-a*cap))
                     for t,a,b,c,base in items),default=0)
            s.append(max(x,s[-1]*j//(j-1) if s else 0))
        denom = product_test(s)*delta
        if denom*l*l>R**8:
            return 0
        lo,hi = 0,cap
        while hi>lo+1:
            mid = (lo+hi)//2
            if product_test(s,mid)*delta*l*l>R**8:
                hi = mid
            else:
                lo = mid
        if hi==cap:
            break
        cap = hi
    return isqrt(R**8//denom) if denom else None


def fields():
    seen = set()
    for n,ds in conductors():
        if (n,ds) in seen:
            continue
        seen.add((n,ds))
        h = index_bound(n,ds)
        if h!=0:
            yield n,ds,h,index_bound(n,ds,True)


def run():
    L = list(fields())
    for n,ds,h,k in L:
        print("Octic",n,tuple(d for d,t in ds),h,k)
    print("Octic profiles",len(L),sum(k!=0 for n,ds,h,k in L))


if __name__=='__main__':
    run()
