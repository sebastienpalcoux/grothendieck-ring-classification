"""Integral scalar rows accompanying one real matrix block and a dimension pair."""
from fractions import Fraction as Q
from math import gcd, isqrt, prod, lcm
from functools import lru_cache
from itertools import combinations_with_replacement, product
from manyorbits import square_part
from ncfour import discriminants


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


@lru_cache(maxsize=512)
def square_residues(A):
    table={}
    for x in range(A):
        table.setdefault(x*x%A,[]).append(x)
    return table


@lru_cache(maxsize=1024)
def positions(b,f,g,p,q,pair):
    """List all diagonal matrix lengths and trace values, retaining the square."""
    A=b*f*g-2*f*g-b*(g+f)
    J=b if pair else 0
    t_max=isqrt((2*b-4)//(1+pair))
    res=[]
    for t in range(-t_max,t_max+1):
        x=(b*A-b*((b-2)*g-b)*p*p-b*((b-2)*f-b)*q*q
           -f*g*t*t-2*b*(g*p+f*q)*t-2*b*b*p*q)
        if x<=0:
            continue
        Lmin=(t*t+J+1)//2
        if x<=Lmin*A:
            continue
        for i in square_residues(A).get(x%A,()):
            for r in range(i or A,isqrt(x-Lmin*A)+1,A):
                L=(x-r*r)//A
                if L<b and (L-t-J)%2==0:
                    res.append((p,q,t,L,r))
    return tuple(sorted(res))


def matrix_entry(b,f,g,x,y):
    # Unequal simple basis positions.
    A=b*f*g-2*f*g-b*(g+f)
    p,q,t,L,r=x
    P,U,T,K,R=y
    num=-(b*((b-2)*g-b)*p*P+b*((b-2)*f-b)*q*U
          +f*g*t*T+b*((g*p+f*q)*T+(g*P+f*U)*t)
          +b*b*(p*U+P*q)+r*R)
    a,d=divmod(num,A)
    if d or a*a>L*K:
        return None
    return a


def planes(b,f,g,scalars):
    # The last coordinate stands for the transposed pair.
    groups=[positions(b,f,g,p,q,i==5) for i,(p,q) in enumerate(scalars)]
    if not all(groups):
        return
    order=sorted(range(6),key=lambda i: (i!=5,len(groups[i])))
    vector=[None]*6
    def fill(n,T,V,P,Q0,J,K,R):
        if n==6:
            if T==V==P==Q0==J==K==R==0:
                yield tuple(vector)
            return
        i=order[n]
        w=1+(i==5)
        for x in groups[i]:
            p,q,t,L,r=x
            if t*t*w>T or L*w>V or r*r*w>R:
                continue
            if i>0 and i<5 and scalars[i-1]==scalars[i] and vector[i-1]>x:
                continue
            if not all(matrix_entry(b,f,g,x,vector[j]) is not None for j in order[:n]):
                continue
            vector[i]=x
            yield from fill(n+1,T-w*t*t,V-w*L,P-w*p*t,Q0-w*q*t,
                            J-w*p*r,K-w*q*r,R-w*r*r)
    A=b*f*g-2*f*g-b*(g+f)
    for v in fill(0,2*b-4,4*b-2,-2,-2,0,0,b*A):
        if sum(t*r for p,q,t,L,r in v+v[-1:])==0:
            yield v


def threes(b,g):
    # The 3-row is supported on the unit and two self-duals.
    from integral import signed_rows
    rem=g-1
    for x in range(-isqrt(rem),isqrt(rem)+1):
        y=x+1
        m=rem-x*x-y*y
        if m<0 or not positions(b,3,g,1,x,False) or not positions(b,3,g,-1,y,False):
            continue
        for a,c,d,v in signed_rows((1,1,1,2),m):
            if a<=c<=d:
                yield ((1,x),(-1,y),(0,a),(0,c),(0,d),(0,v))


def disc(b,f,g):
    s=1-Q(2,b)-Q(1,f)-Q(1,g)
    if s<=0 or s>Q(531,1000):
        return
    m=square_part(f*g)[0]
    for c in discriminants(int(2*(8/(7*s))**2)):
        if c % m or c*(7*s/8)**2>gcd(c,2):
            continue
        if f==3 and (c%3 or s>Q(3,8) or (b%2 and c*(7*s/8)**2>1)):
            continue
        yield c


def split():
    for b in range(6,12):
        for g in range(6,76,3):
            s=Q(2,3)-Q(1,g)-Q(2,b)
            if not 0<s<=Q(8,25):
                continue
            if not any(q>0 and q%1==0 for m in range(1,b)
                       for q in [g*(Q(1,3)-Q(m,b))]):
                continue
            ds=[c for c in discriminants(int(2*(8/(7*s))**2))
                if c%3==1 and c%square_part(3*g)[0]==0
                and c*(7*s/8)**2<=(1 if b%2 else gcd(c,2))]
            if ds:
                yield b,g

def triples():
    for b in range(5,49):
        if b%3==0:
            continue
        for g in range(4,300):
            if g%3==0 or Q(2,3)-Q(2,b)-Q(1,g)>Q(3,8):
                continue
            ds=list(disc(b,3,g))
            if not ds:
                continue
            for v in threes(b,g):
                for plane in planes(b,3,g,v):
                    yield (b,3,g),ds,plane



def congruence(r0,d0,a,b):
    """Intersect k=r0 mod d0 with a+b*k in Z."""
    c=lcm(a.denominator,b.denominator)
    m=int(c*b)
    u=int(c*a)
    h=gcd(c,m*d0)
    if (u+r0*m)%h:
        return None
    j=(-(u+r0*m)//h)*pow(m*d0//h,-1,c//h)%(c//h)
    return r0+j*d0, d0*(c//h)


def classes(b,f,g,v,dis=1):
    L=v+v[-1:]
    p,q,t,l,r=zip(*L)
    s=1-Q(2,b)-Q(1,f)-Q(1,g)
    w=[x//gcd(*r) for x in r]
    W=dot(w,w)
    if dis==1:
        a=[-(Q(x,f)+Q(y,g)+Q(z,b))/s for x,y,z in zip(p,q,t)]
        G=[[l[i] if i==j else matrix_entry(b,f,g,L[i],L[j])
            for j in range(7)] for i in range(7)]
        def extra(i,j,k):
            return Q(p[i]*p[j]*p[k],f)+Q(q[i]*q[j]*q[k],g)
    else:
        a=[-(Q(x,f)+Q(z,b))/s for x,z in zip(p,t)]
        G=[[b*((i==j)-s*a[i]*a[j]-Q(w[i]*w[j],W)
            -Q(p[i]*p[j]+dis*q[i]*q[j],2*f))
            for j in range(7)] for i in range(7)]
        if any(x%1 for row in G for x in row):
            return
        G=[list(map(int,row)) for row in G]
        def extra(i,j,k):
            return Q(p[i]*p[j]*p[k]+dis*(p[i]*q[j]*q[k]+p[j]*q[k]*q[i]
                     +p[k]*q[i]*q[j]),4*f)
    H=[[2*G[i][j]-t[i]*t[j] for j in range(7)] for i in range(7)]
    star=[0,1,2,3,4,6,5]
    k0=(0,1)
    for i in range(7):
        k0=congruence(*k0,2*a[i],w[i]/s)
        if not k0:
            return
        k0=congruence(*k0,a[i]*a[i]-w[i]**2/(s*W),a[i]*w[i]/s)
        if not k0:
            return
    for i,j,k in combinations_with_replacement(range(7),3):
        h2=sum(H[i][u]*(H[j][v]*H[k][x]-H[j][x]*H[k][v])
               for u,v,x in ((i,j,k),(j,k,i),(k,i,j)))
        h=isqrt(h2)//(2*b)
        if h*h*4*b*b != h2:
            return
        scalar=(s*a[i]*a[j]*a[k]+(a[i]*w[j]*w[k]+a[j]*w[i]*w[k]+a[k]*w[i]*w[j])/W
                +extra(i,j,k))
        matrix=Q(t[i]*G[j][star[k]]+t[j]*G[i][star[k]]
                 +t[k]*G[i][star[j]]-t[i]*t[j]*t[k],2*b)
        k0=congruence(*k0,scalar+matrix+Q(h,2),w[i]*w[j]*w[k]/(s*W))
        if not k0:
            return
    return k0,s,w,W,a


def divisor_test(s,W,w,a,r,M):
    # k = r + M j. Use one nonconstant linear divisor of the norm.
    from integral import divisors
    def norm(j):
        return ((r+M*j)**2*W+4*s)/s**3
    A=M**2*W/s**3
    B=2*r*M*W/s**3
    C=norm(0)
    rows=[]
    for wi,ai in zip(w,a):
        if not ai:
            continue
        u=ai*ai+ai*wi*r/s-wi*wi/(s*W)
        v=ai*wi*M/s
        assert u%1==v%1==0
        rows.append((A*u*u-B*u*v+C*v*v,u,v))
    R,u,v=min(rows)
    # R/(u+v*j) is integral since A,B are integral here.
    assert R%1==A%1==B%1==0 and R>0
    return [r+M*j for m in divisors(int(R)) for d in (m,-m)
            if (d-u)%v==0 for j in [int((d-u)/v)]
            if j>=0 and norm(j)%d==0]


def run():
    from collections import Counter
    pairs=list(split())
    print('  Three-row, split (b,g)',pairs)
    for b,g in pairs:
        assert not any(True for v in threes(b,g) for w in planes(b,3,g,v))
    count=Counter()
    cases=set()
    for (b,f,g),ds,v in triples():
        count['planes']+=1
        cls=classes(b,f,g,v)
        if not cls:
            continue
        count['integral']+=1
        (r,M),s,w,W,a=cls
        r=r or M
        for c in ds:
            t=1 if b%2 else gcd(c,2)
            if c*s*s*r*r*W>t*(r*r*W+4*s):
                continue
            cases.add((b,g,c,W,r,M))
            if b==11:
                assert not divisor_test(s,W,w,a,r,M)
            if b in (34,44):
                assert (r*r*W+4*s)/s**3>20000**2
    print('  Three-row:',dict(count))
    print('  (b,g,c,W,k,period)',sorted(cases))
    assert cases == {(b,4,12,W,x,L) for b,W,r,L in (
        (11,341,114,961),(20,95,39,361),(34,1241,2385,5329),
        (44,539,209,2401)) for x in (r,L-r)}


if __name__=='__main__':
    run()
