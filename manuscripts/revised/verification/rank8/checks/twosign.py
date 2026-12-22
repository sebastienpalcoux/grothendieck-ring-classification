"""Two negative four-rows. Comparison of the quadratic orders.

The relative rotation test is only needed when there are three
positive pairs on the signed side and the dimension index is large.
"""
from math import isqrt, gcd, lcm, prod
from fractions import Fraction as Q
from collections import Counter
from integral import divisors, factors
from twoeight import div, square


def upper(x):
    # An upper bound on sqrt(x), rounded out even at rational squares.
    if x<0:
        raise ValueError(x)
    return Q(1+isqrt(int(10**12*x)),10**6)


def intervals():
    # The first projection and t > .045 already exclude c >= 13.
    for c,b in [(5,Q(946,100)),(8,Q(5826,1000)),
                (12,Q(692,100))]:
        for N in (8,6):
            for i in range(100):
                u,t = Q(i,1000),Q(i+1,1000)
                R = 1-upper(2*(12-N)*t*(Q(1,2)-t))
                s = b*u
                if 999*c*s*s > (1 if c==5 else 2)*1000:
                    continue
                cap = Q(4,c)-Q(1998,1000)*s*s
                if cap<0:
                    continue
                p = t/5000
                v = 2*upper(N*p)
                low = max(0,u+R-2*p-v)
                H = min(upper(cap)-u+2*p+v,
                        2*t+upper((N-2)*t*(1-2*t)))
                if c==5:
                    H = min(H,upper(Q(1,c))+v)
                if R>H:
                    continue
                yield c,N,i
                assert c==8 and N==6 and 45<=i<=65
                # Extra pairs of index >=2, with possibly a small omitted pair
                P = (Q(1,2)-u)/34
                norm = 6-R*R/t
                assert norm>=0
                for a,m in ((2,0),(1,Q(1,50))):
                    x = Q(3,2)-t-H-2*P-m-upper(norm*(4*P+m))
                    assert x>0 and low*low+x*x/a>cap


def fundamental(c):
    if c%4==0 and c//4%4 in (2,3):
        s=c//4
    elif c%4==1:
        s=c
    else:
        return False
    return all(v==1 for p,v in factors(s))


def fields():
    for c in range(5,476):
        if not fundamental(c):
            continue
        limit = 250**2+2
        for v in range(1,limit//isqrt(c)+1):
            a=c*v*v+4
            if a>limit**2:
                break
            if square(a):
                yield c,isqrt(a)
                break


def init(c,a,limit=10**58):
    global C,B,T,M,step
    b=prod(p for p,v in factors(a+2) if v%2)
    T=[2,a]
    while T[-1]<limit:
        T.append(a*T[-1]-T[-2])
    B=[b if i%2 else 1 for i in range(len(T))]
    C=[isqrt((t+2)//d) for t,d in zip(T,B)]
    M=[z*(t-2) for z,t in zip(C,T)]
    assert all(d*z*z==t+2 for d,z,t in zip(B,C,T))
    step=[lcm(prod(p**((v+1-(d%p==0))//2) for p,v in factors(c)),
              c//gcd(d*z,c)) for d,z in zip(B,C)]


def parameters(c):
    for gap,x in enumerate(T):
        if x>250**2+2:
            break
        if not gap:
            continue
        for parity in (0,1):
            bn,be=B[(parity+gap)%2],B[parity]
            w=bn//gcd(bn,be)
            for q in range(w,isqrt(249*bn//be)+1,w):
                a=q*q*be//bn
                d=a*(x-2)
                if d>=250**2 or a*a+1>=a*x or a%2==0 or d%(4*c):
                    continue
                for e in range(parity,len(T)-gap,2):
                    n=e+gap
                    if C[e]>=10**24:
                        break
                    if c==5 and (n%3 or e%3):
                        continue
                    if n<2:
                        continue
                    assert T[n]<10**58
                    if 2*q*C[n]>=250*C[e]:
                        continue
                    if c*(T[n]-2)*q*q>=gcd(c,2)*B[n]*(250*C[e])**2:
                        continue
                    yield n,e,q,d


def valid(c,n,e,q,k):
    if k%4 or k%(q*step[n]) or k%step[e]:
        return False
    if k<=2*q*C[n] or k>=250*C[e]:
        return False
    if k*k*B[e]%16 or (k//q)**2*B[n]%16:
        return False
    if pow((k//q)**2*B[n],10,k*k*B[e]):
        return False
    if c*(T[n]-2)*q*q>gcd(c,2)*B[n]*k*k:
        return False
    return True


def bases(c):
    # Small T_e via the scale directly. Large T_e via the determinant.
    for n,e,q,d in parameters(c):
        lo=2*q*C[n]
        if T[e]<=5000:
            inc=lcm(4,step[e],q*step[n])
            for k in range((1+lo//inc)*inc,250*C[e],inc):
                if valid(c,n,e,q,k):
                    yield n,e,q,k
            continue
        x=isqrt(d*(T[e]-2)//B[e])
        assert x*x*B[e]==d*(T[e]-2)
        g=gcd(d//B[e],x,M[e])
        cap=100 if c==8 and n==e+2 and q==1 else 1
        if 4*cap**3*d*d*g*g<lo:
            continue
        for L in range(1,cap+1):
            if L>1 and (L%2 or L<6):
                continue
            for j in range(2 if c<13 else 1,n):
                if C[e]+L*g*C[j]<=q*C[n]:
                    continue
                for r in div(g*L):
                    if r*B[e]%B[j]:
                        continue
                    a=C[e]+r*C[j]
                    if a<=q*C[n] or 2*a>=250*C[e]:
                        continue
                    h=r*r*B[e]//B[j]
                    assert h>1
                    bound=gcd(4*L*d*d*(h-1)//B[e],
                              g*L*(T[e]-T[j]),L*(M[e]+r*M[j]))
                    if bound<=lo:
                        continue
                    if L>1:
                        k,b=divmod(2*L*a,L-4)
                        if b or bound%k or k%r or k%L:
                            continue
                        if valid(c,n,e,q,k):
                            yield n,e,q,k
                    else:
                        assert bound<10**15
                        for k in div(bound):
                            if k>2*a and k%r==0 and valid(c,n,e,q,k):
                                yield n,e,q,k


def options(c,n,e,k,room):
    for i in range(1,n):
        for b in div(k):
            if C[i]*k>=room*b or b*b*B[i]%c:
                continue
            r=k//b
            if r*B[e]%B[i]:
                continue
            yield (i,r)


def loss(i,r):
    return r*r*(T[i]-2)*(B[1]//B[i])


def cost(i,c):
    if i==1 and c in (5,8,12):
        return C[i]
    return 1+(B[i]<4)


def atoms(c,n,e,q,k,z,side):
    # On each side z is 1 (signed) or q (ordinary).
    X=e if side else n
    room=k//2-z*C[X]
    R=loss(n,q)
    P=B[1]*k*k
    cap=(min(gcd(c,4)*P//c,4*P//c-2*R)-loss(e,1) if side
         else min(gcd(c,2)*P//c,(4*P//c-loss(e,1))//2)-R)
    if cap<0:
        return
    base=z*M[X]
    delta=q*C[n]-C[e] if side else 0
    ix0=2 if c<13 and side else 1
    def good(w):
        if sum(M[i]*r for i,r in w)%k:
            return False
        if sum(M[i]*r*T[i] for i,r in w)%k:
            return False
        if any((k//r)%step[i] for i,r in w if w.count((i,r))==1):
            return False
        return sum(loss(i,r) for i,r in w[1:])<=cap
    if not side and base%k==0:
        yield ((X,z),),room
    o=[(i,r) for i,r in options(c,n,e,k,room) if loss(i,r)<=cap]
    pools={}
    for i,r in o:
        pools.setdefault(C[i]*r,[]).append((i,r))
    for j,r in o:
        if j<ix0:
            continue
        left=room-C[j]*r
        deficit=delta-(C[j]-cost(j,c))*r
        w=((X,z),(j,r))
        if deficit<=0 and good(w):
            yield w,left
        for i,b in pools.get(left,()):
            if (i,b)>(j,r) or deficit>(C[i]-cost(i,c))*b:
                continue
            both=w+((i,b),)
            if good(both):
                yield both,0


def smallstat(k,s,r,low=3):
    # s slots, r/k of reciprocal mass. Use divisors v=k/f.
    if s==0:
        if r==0:
            yield ()
        return
    if s==1:
        if r and k%r==0 and k//r>=low:
            yield (k//r,)
        return
    for f in div(k):
        if f*r>s*k:
            break
        if f<low or f*r<=k:
            continue
        for z in smallstat(k,s-1,r-k//f,f):
            yield (f,)+z


def det(c,k,w,F):
    # Only use the square class when the algebra is already specified.
    if len(set(F))<len(F) or len(set(w))<len(w):
        return True
    return square(c**len(w)*prod(F)*prod(B[i] for i,r in w))


def spectra(c,n,e,q,k,side):
    for w,left in atoms(c,n,e,q,k,1 if side else q,side):
        for F in smallstat(k,6-2*len(w),left):
            if not det(c,k,w,F):
                continue
            yield w,F


def pairs(c,counts):
    for n,e,q,k in sorted(set(bases(c))):
        counts['bases']+=1
        for w,F in spectra(c,n,e,q,k,True):
            counts['signed']+=1
            for v,G in spectra(c,n,e,q,k,False):
                if [a for a in F if a%2]!=[a for a in G if a%2]:
                    continue
                if sorted((i,r) for i,r in w if B[i]*(k//r)%2)!=sorted(
                         (i,r) for i,r in v if B[i]*(k//r)%2):
                    continue
                J=B[1]*k*k
                if c*(sum(loss(*t) for t in w)+2*sum(loss(*t) for t in v))>4*J:
                    continue
                counts['both']+=1
                m=sum(M[i]*r for i,r in v)-sum(M[i]*r for i,r in w)
                if m<0 or m%(4*k):
                    continue
                if T[1]%2 and sum(i%3!=0 for i,r in w)!=sum(i%3!=0 for i,r in v):
                    continue
                counts['moments']+=1
                yield k,w,F,v,G


def cases(k,w,F,v,G):
    e=w[0][0]
    n,q=v[0]
    t,s=Q(C[e],k),Q(q*C[n],k)
    if any(Q(1,f)-Q(1,l)==t for f in F for l in F):
        yield "double"
    if t>=Q(45,1000):
        yield "four"
    if t>Q(3,100) and any(t>Q(1,4)-Q(1,l) and l%4==0 for l in F):
        if any(s>Q(1,4)-Q(1,l) and l%4==0 and l>=8 for l in G):
            yield "negative"


# Work in Z[sqrt(2)]. An evaluation is (a,b) for a+b sqrt(2).
def mul(x,y):
    a,b=x
    h,j=y
    return (a*h+2*b*j,a*j+b*h)


def conj(x):
    return x[0],-x[1]


def prim(i):
    a=B[i]*C[i]//2
    h=isqrt(B[i]*(T[i]-2)//8)
    assert a*a-2*h*h==B[i]
    return a,h


def choices(k,w,F,m):
    if not w:
        if F:
            f=F[0]
            for a in range(1,m//(k//f)+1):
                for tail in choices(k,(),F[1:],m-a*(k//f)):
                    yield ((-1,k//f,(a,0)),)+tail
        elif m==0:
            yield ()
        return
    i,r=w[0]
    for x in range(1,m//r+1):
        bnd=isqrt((x*x-1)//2)
        for tail in choices(k,w[1:],F,m-x*r):
            for y in range(-bnd,bnd+1):
                a,b=mul(prim(i),(x,y))
                if (a|b)%2==0:
                    yield ((i,r,(a//2,b//2)),)+tail


def powers(x):
    y=mul(x,x)
    return (1,0),x,y,mul(x,y)


def integral(k,rows):
    points=[]
    for i,r,x in rows:
        if i==-1:
            points.append((r,(1,0),powers(x),powers((1,0))))
        else:
            w=T[i]//2,isqrt((T[i]**2-4)//8)
            points.append((2*r//B[i],conj(prim(i)),powers(x),powers(w)))
    for a,b,h in [(0,1,0),(1,0,1),(2,0,0),(1,1,0)]+[
            (a,b,h) for a in range(4) for b in range(4) for h in range(4)]:
        num=k//2
        for r,v,x,w in points:
            num+=r*mul(mul(v,w[h]),mul(x[a],conj(x[b])))[0]
        if num%k:
            return False
    return True


def projections(k,w,F,v):
    e=w[0][0]
    n,q=v[0]
    assert n==e+2 and q==1
    reps=[(w[1:],F)]
    if len(F)==2 and F[0]==F[1]:
        reps.append((w[1:]+((0,k//F[0]),),()))
    for pairs,static in reps:
        for z in choices(k,pairs,static,k//2-C[n]):
            rows=((e,1,(3,-2)),)+z
            if integral(k,rows):
                yield rows


def run():
    survivor=list(intervals())
    assert survivor==[(8,6,i) for i in range(45,66)]
    counts=Counter()
    spectra=set()
    for c,x in fields():
        init(c,x)
        for k,w,F,v,G in pairs(c,counts):
            typ=list(cases(k,w,F,v,G))
            if not typ:
                continue
            assert typ==["four"] and c==8 and v[0]==(w[0][0]+2,1)
            counts['overlap']+=1
            spectra.add((k,w,F))
    print("Quadratic comparison",dict(counts))
    print("Signed systems at eight",len(spectra))
    init(8,6)
    cols=Counter()
    for k,w,F in sorted(spectra):
        v=((w[0][0]+2,1),)
        for rows in projections(k,w,F,v):
            assert any(i>0 and value==(3,2) for i,r,value in rows[1:])
            cols[k]+=1
    print("Columns by scale",sorted(cols.items()))


if __name__=="__main__":
    run()
