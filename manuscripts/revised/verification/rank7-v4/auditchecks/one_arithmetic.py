"""Independent finite and symbolic static prefixes in §16.
One purpose of this check is to see what happens without any early
moment interval for the finite part. Progressions use full finite-group
multiples and strip prime divisors; local blocks use a matching graph.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from one_end import *
from collections import Counter
from functools import lru_cache
import q_five_arithmetic as orig
@cache
def prime(n):return tuple(sw.prime_parts(n))
@cache
def fundamental_d(n):
    if n==1 or not n:return False
    if n%4!=1:
        if n%4 or (n//4)%4 not in (2,3):return False
        n//=4
    return all(j==1 for p,j in prime(abs(n)))
def val(n,p):
    assert n
    a=0
    while n%p==0:n//=p;a+=1
    return a
def split(d,p):
    if p==2:return d%8==1
    return pow(d,(p-1)//2,p)==1
@cache
def basic(c):
    t=least(c)
    b=prod(p for p,j in prime(2*c) if val(t+2,p)%2)
    assert not (t+2)%b and sw.issquare((t+2)//b)
    return b
@cache
def fieldtypes(f,r):
    out=[((1,1,f),)*r]
    if r>=2:
        for e in sw.divs(2*f):
            if e>f:continue
            for d in (-e,e):
                if not fundamental_d(d) or d<0 and f%e:continue
                out.append(((2,d,f),)+((1,1,f),)*(r-2))
    if r==3:
        possible=[p for p,j in prime(f) if p%3==1]+([9] if f%3==0 else [])
        for mask in product([0,1],repeat=len(possible)):
            a=prod(x for x,b in zip(possible,mask) if b)
            if a>1 and f**3%(a*a)==0:out.append(((3,a,f),))
    return out
def families(c,fs):
    if 5 in fs and (fs.count(5)>2 or any(g%25==0 for g in fs)):return
    for t in product(*(fieldtypes(f,r) for f,r in Counter(fs).items())):
        fac=sum(t,())
        neg=[(abs(d),f) for j,d,f in fac if j==2 and d<0]
        if len(neg)==1 and not sw.issquare(neg[0][1]//neg[0][0]):continue
        if not split(c,5) and fac.count((1,1,5))>=2:continue
        yield fac
def cls(c,F,e):
    a=c*(basic(c) if e else 1)
    for j,d,f in F:
        a*=f if j%2 else 1
        if j==2:a*=abs(d)
    # The prime set is known from the small factors in the product.
    r={p for p,z in prime(c)}
    for j,d,f in F:
        r.update(p for p,z in prime(f))
        r.update(p for p,z in prime(abs(d)))
    k=prod(p for p in r if val(a,p)%2)
    assert sw.issquare(a//k)
    return k
def trace(T,n,m=0):
    # Trace of the nth power of the companion matrix via binary powering.
    A=(0,-1,1,T)
    U=(1,0,0,1)
    def mul(x,y):
        a,b,c,d=x
        e,f,g,h=y
        z=(a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h)
        return tuple(v%m for v in z) if m else z
    while n:
        if n%2:U=mul(A,U)
        n//=2
        if n:A=mul(A,A)
    return (U[0]+U[3])%m if m else U[0]+U[3]
@lru_cache(maxsize=100000)
def period(c,p,e):
    # The norm-one unit reduces to order dividing p^2-1 in the
    # semisimple quotient. The nilpotent kernel at level 1 has
    # exponent dividing p. Each further level costs a factor p.
    m=p**e
    T=least(c)
    q=(p*p-1)*m
    assert trace(T,q,m)==2
    for a in [v for v,j in prime(p*p-1)]+[p]:
        while q%a==0 and trace(T,q//a,m)==2:q//=a
    return q
def stack(congs):
    a,b=0,1
    for u,t in sorted(congs,key=lambda z:-z[1]):
        g=gcd(b,t)
        if (u-a)%g:return
        x=((u-a)//g)*pow(b//g,-1,t//g)%(t//g)
        a+=b*x
        b*=t//g
    assert 0<=a<b
    return a or b,b
@cache
def two_data(c,e):
    T=least(c)
    m=3 if T%2 else 1
    out=[]
    for i in ([0] if e else [1,2]):
        r=trace(T,m*2**i)
        out.append((i,m,val(r-2,2),val(r+2,2)))
    assert e or out[-1][-1]==2
    return out
def progs(c,fs,e):
    L=lcm(*fs)
    A=L-sum(L//x for x in fs)
    if A<=0 or c*(A*A-4)>L*L:return ()
    g=gcd(A,L)
    if g&(g-1):return ()
    equations=[]
    for p,u in prime(A):
        if p==2:continue
        h=period(c,p,2*u)
        if h%2 or (trace(least(c),h//2,p**(2*u))+2)%(p**(2*u)):return ()
        equations.append((h//2,h))
    for p,v in prime(L):
        if p>2:equations.append((0,period(c,p,v)))
    result=[]
    a,b=val(A,2),val(L,2)
    for i,m,r,z in two_data(c,e):
        w=z+2*(b-a)
        if z<2*a or w<val(c,2):continue
        if i<2:
            if b>r:continue
            dy=(m<<i,m<<(i+1))
        else:
            j=i+max(0,(b-r+1)//2)
            dy=(0,m<<j)
        sol=stack(equations+[dy])
        if sol is None:continue
        n,d=sol
        t=trace(least(c),min(n,200))
        if c*A*A*(t-2)>L*L*(t+2):continue
        for x in (n,n+d,n+2*d):
            assert x%2==e and (trace(least(c),x,L)-2)%L==0 and (trace(least(c),x,A*A)+2)%(A*A)==0
            assert val(trace(least(c),x,2**(z+1))+2,2)==z
        result.append((n,d,w))
    return tuple(result)
def possible(c,fac,p,s):
    # Each marked local line must be covered by one disjoint edge.
    atoms=[]
    def line(f):
        return Q(1,f),True,val(f,p)==1
    for j,d,f in fac:
        if f%p:continue
        if j==1 or j==2 and split(d,p):
            atoms.append([[line(f)]*j])
        elif j==3 and d%p:
            atoms.append([[line(f)]*3,[(Q(3,f),False,False)]])
        else:atoms.append([[(Q(j,f),d%p==0,False)]])
    perron=[(None,True,False)]*2 if split(c,p) else [(s,c%p==0,False)]
    for t in product(*atoms):
        table=perron+sum(t,[])
        active=sum(1<<j for j,(_,_,b) in enumerate(table) if b)
        if not active:return True
        cover={0}
        for j,(y,r,a) in enumerate(table):
            for k,(z,R,b) in enumerate(table[:j]):
                if not ((a and R) or (b and r)):continue
                if y!=None and z!=None and (y+z).denominator%p==0:continue
                mask=(1<<j)|(1<<k)
                cover|={m|mask for m in cover if not m&mask}
        if any((active&m)==active for m in cover):return True
    return False
def sqrtplus(x):
    a=Q(x)
    return Q(isqrt(a.numerator*10**20//a.denominator)+1,10**10)
def interval(c,fs,low,high,p,R):
    J=low*low+sum(Q(2,f*f) for f in fs)
    if J>=1:return 1,-1
    u=max(3*J-1-high,Q(1,7)-2*high,2*low-1,4*low-3+2*(1-high)**2/(1-J))
    t=sqrtplus(Q(1,c))
    w=2*sqrtplus(R*p)
    if c%2==0:
        v=2*t+w-2*low+4*p
        return max(u,-v),v
    a=3*t+8*p+w-4*low
    if c%8==1:return max(u,-t-w,-a),t+w
    return max(u,-t-w),min(t+w,a)
def reciprocal(fs):return 1-sum(Q(1,f) for f in fs)
def coarse(c,fs):
    b=reciprocal(fs)
    a=b-Q(1,fs[-1])
    L=lcm(*fs)
    if a<=0:return True
    if a*a>Q(1,c)+Q(4,L*L):return False
    if a*a*L*L<=2:return True
    lo,hi=interval(c,fs,a,b,a/(L*L*a*a-2),7)
    if fs.count(5)==2 and not split(c,5) and not any(x>5 and x%5==0 for x in fs):
        lo=max(lo,2*a-Q(3,5))
    return lo<=hi
def prefix(c):
    def visit(s,fs):
        if len(fs)==4:
            yield fs
            return
        left=5-len(fs)
        lo=4 if not fs else max(fs[-1],5)
        top=9 if not fs else 199 if fs[:3]==(4,5,5) else 599
        a,b=s.as_integer_ratio()
        for x in range(lo,top+1):
            # Do not use an early break on the energy test.
            z=max(0,a*x-left*b)
            if c*z*z>b*b*(x*x+4*c):continue
            if fs.count(x)>=3 or (fs.count(5)==2 and x==5) or (5 in fs and x%25==0):continue
            yield from visit(s-Q(1,x),fs+(x,))
    yield from visit(Q(1),())
def finite():
    cnt=Counter()
    wide=set()
    final=set()
    for c in range(5,780):
        if not fundamental_d(c):continue
        for fs in prefix(c):
            cnt['prefix']+=1
            h=fs[-1]
            # Include every possible last codegree for k>h via k=C v^2
            # but do not use any moment interval, energy break or thinning.
            K={h} if fs.count(h)<3 else set()
            for C in {cls(c,f,e) for f in families(c,fs) for e in (0,1)}:
                K.update(C*x*x for x in range(isqrt(h//C)+1,isqrt(2999//C)+1))
            good=None
            for k in K:
                F=fs+(k,)
                if F==(4,5,5,6,6):continue
                s=reciprocal(F)
                L=lcm(*F)
                if s<=0 or s*s>Q(1,c)+Q(4,L*L):continue
                g=L//s.denominator
                if g&(g-1):continue
                for fac in families(c,F):
                    for e in range(2):
                        if cls(c,fac,e)!=1:continue
                        cnt['det']+=1
                        p=progs(c,F,e)
                        if not p:continue
                        cnt['progression']+=1
                        if not all(possible(c,fac,l,s) for l in set(l for x in F for l,_ in prime(x))):continue
                        if good is None:good=coarse(c,fs)
                        key=(c,F,fac,e,p)
                        wide.add(key)
                        if good:final.add(key)
    ref=set(orig.finite())
    print('Finite §16 single',dict(cnt),'broad',len(wide),'with early cut',len(final))
    assert final==ref,(len(ref),len(final),list(ref-final)[:2],list(final-ref)[:2])
    assert len(ref)==287 and len(wide)==465
    return wide-final
def repeated():
    answer=set()
    for g in range(6,14):
        for f in range(4,500):
            fs=(g,g,g,g,f)
            s=reciprocal(fs)
            L=lcm(g,f)
            A=int(s*L)
            if s*s>Q(1,5)+Q(4,L*L):continue
            for c in range(5,217):
                if not fundamental_d(c) or s*s>Q(1,c)+Q(4,L*L):continue
                for e in range(2):
                    prog=progs(c,fs,e)
                    if not prog:continue
                    n=min(x for x,y,z in prog)
                    p=min(s/trace(least(c),min(n,80)),Q(2,L*L)/s)
                    low,high=interval(c,fs,s,s,p,3 if g==6 else 7)
                    if low>high:continue
                    if (g%2 or g==6) and g!=f:
                        if not any(low<=1-Q(4,g)-Q(t,f)<=high for t in range(-isqrt(7*f),isqrt(7*f)+1)
                                   if (t==1 if f%2 else t%2==0)):continue
                    for V in sw.divs(gcd(L*L,prod(fs))):
                        if (s*V)%1 or not sw.issquare(V*c*(basic(c) if e else 1)):continue
                        answer.add((g,f,int(s*V),c,e))
    ref=set(repeat.arithmetic())
    print('Repeated §16 records',len(answer))
    assert len(ref)==43 and ref==answer,(ref-answer,answer-ref)
if __name__=='__main__':
    repeated()
    run(finite())
