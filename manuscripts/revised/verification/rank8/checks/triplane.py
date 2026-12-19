"""Positive character rows at two fixed points and a quadratic vacuum."""
from collections import Counter
from functools import lru_cache,cache
from math import gcd,lcm,isqrt,prod
from itertools import combinations_with_replacement
from fractions import Fraction as Q
from twostatic import merge
from tristatic import lists, choices, possiblefields, parity, moment, sf, traces, square

P=(2,2,2,1,1)

def dot(a,b):
    return 2*(a[0]*b[0]+a[1]*b[1]+a[2]*b[2])+a[3]*b[3]+a[4]*b[4]

# Integral elimination. Free columns parametrize the nullspace,
# up to a single common denominator d. Column zero remains free.
@lru_cache(100000)
def null(R):
    V = [[x * a for x, a in zip(row, P)] for row in R]
    pp = []
    for i in range(1, 5):
        k = len(pp)
        r = next((l for l in range(k, len(V)) if V[l][i]), None)
        if r is None:
            continue
        V[r], V[k] = (V[k], V[r])
        for l in range(len(V)):
            if k == l or not V[l][i]:
                continue
            v = [z * V[k][i] - V[l][i] * y for z, y in zip(V[l], V[k])]
            t = gcd(*v)
            if not t:
                return
            V[l] = [h // t for h in v]
        pp.append(i)
    if len(pp) < len(R):
        return
    d = lcm(*(V[k][i] for k, i in enumerate(pp)))
    F = []
    for j in range(5):
        if j in pp:
            continue
        x = [0] * 5
        x[j] = d
        for k, i in enumerate(pp):
            x[i] = -d * V[k][j] // V[k][i]
        F.append((P[j], tuple(x)))
    return (d, tuple(F))


# Fix the first coordinate. Range over the free coordinates other
# than the last, then solve one quadratic exactly.
@lru_cache(20000)
def sphere(R, f, c):
    n = null(R)
    if not n or f < 2 * c * c:
        return ()
    d, M = n
    if len(M) == 1:
        if all((c * x % d == 0 for x in M[0][1])):
            u = tuple((x * c // d for x in M[0][1]))
            return (u,) if dot(u, u) == f else ()
        return ()
    w = M[-1][1]
    A = dot(w, w)
    out = []

    def rec(j, v, N):
        if j == len(M) - 1:
            b = dot(v, w)
            D = b * b + A * (f * d * d - dot(v, v))
            if D < 0 or isqrt(D) ** 2 != D:
                return
            for r in sorted({-b + isqrt(D), -b - isqrt(D)}):
                if r % A:
                    continue
                u = tuple((x + r // A * y for x, y in zip(v, w)))
                if any((x % d for x in u)):
                    continue
                t = tuple((x // d for x in u))
                out.append(t)
            return
        a, u = M[j]
        k = isqrt(N // a)
        for i in range(-k, k + 1):
            rec(j + 1, tuple((x + i * y for x, y in zip(v, u))), N - i * i * a)
    rec(1, tuple((c * x for x in M[0][1])), f - 2 * c * c)
    return tuple(out)



def check(row,t,shared=False):
    if not t:return True
    if min(row)>=0:return False
    if t==1 and not shared:
        if row[4]%2:return False
        if row[3]%2==0:
            if row[1]%2==0:return False
    if sum(bool(a) for a in row[1:])==1:
        i=next(j for j in range(1,5) if row[j])
        # Nonline dimension -2t/(m_i row_i).
        if -P[i]*row[i]>=2*t:return False
    return True


@cache
def frames(f,l,h,d,commuting=False):
    v=((f,1),(l,1),(h,1)) if d==1 else ((f,1),(l,d))
    rows=[(f,1,0)]
    if d==1:
        rows.extend(((l,1,1),(h,1,2)))
    else:
        rows.extend(((2*l,2,1),(2*l//abs(d),0,1)))
    rows.sort()
    s=Q(1,2)-Q(1,f)-Q(1,l)-Q(1,h)

    def rec(R,Y):
        if len(R)==3:
            z=null(R)
            if z is None or len(z[1])!=2:return
            w=z[1][-1][1]
            if min(w)<0:return
            g=gcd(*w)
            normal=tuple(t//g for t in w)
            N=dot(normal,normal)
            if N%s:return
            V=tuple((a,k,Y[i,1] if k==1 else Y[i,2],() if k==1 else Y[i,0])
                    for i,(a,k) in enumerate(v))
            H=(Q(1),)+tuple(-sum(Q(r[i],a) for a,k,r,b in V)/s for i in range(1,5))
            if any(not normal[j] and (H[j]<=1 or H[j]%1) for j in range(1,5)):
                return
            yield V,H,normal,N,int(N/s)
            return
        a,t,i=rows[len(R)]
        for row in sphere(R,a,t):
            # In the commuting case f is the single missed codegree.
            shared=commuting and i!=0
            if not check(row,t,shared):continue
            if t==1:
                if shared and a%4==2:
                    if not row[3]%2:continue
                elif not a%2:
                    if row[3]%2 or not row[1]%2 or row[2]%2!=(a%4==2):continue
            if (i,2-t) in Y and t!=1:
                p,q=(row,Y[i,0]) if t else (Y[i,2],row)
                if any((u-d*v)%2 for u,v in zip(p,q)):continue
            if t==1 and l==h and i==2 and row<Y[1,1]:continue
            yield from rec(R+(row,),{**Y,(i,t):row})
    return tuple(rec((),{}))


@cache
def products(V,s,H,v,N,six):
    # For three free nonline indices subtract the fractional
    # half dictated by the negative table. Other entries are actual
    # multiplicities. Each pair (x,y) denotes x+y*r.
    Z={}
    r,m=0,1
    for t in combinations_with_replacement(range(1,5),3):
        stat=0
        for f,d,a,b in V:
            u=prod(a[i] for i in t)
            if d!=1:
                u=Q(u+d*sum(a[t[i]]*b[t[i-1]]*b[t[i-2]] for i in range(3)),4)
            stat+=Q(u,f)
        x=stat+s*prod(H[i] for i in t)+sum(H[t[i]]*v[t[i-1]]*v[t[i-2]] for i in range(3))/N
        y=prod(v[i] for i in t)/(2*s*N)
        if t[-1]<=2:
            if not y and 2*x<int(t==(1,2,2) or (t==(2,2,2) and six)):
                return
            x-=Q(t==(1,2,2) or (t==(2,2,2) and six),2)
        if y==0 and x<0 or y.denominator%x.denominator:
            return
        a=y.denominator
        b=-int(a*x)*pow(y.numerator,-1,a)%a
        both=merge(r,m,b,a)
        if not both:return
        r,m=both
        Z[t]=x,y
    return r,m,Z


def height_bound(s,H,v,N,Delta):
    caps=[]
    for x,y in zip(H,v):
        if not x*y:continue
        a=x*x-y*y/(s*N)
        b=x*y/(2*s)
        u=lcm(a.denominator,b.denominator)
        a,b=int(a*u),int(b*u)
        C=u*s.denominator**2*(16*b*b+Delta*a*a)
        caps.append((C+abs(a))//abs(b))
    # Verified for every plane reaching this point.
    assert caps
    return min(caps)


def dimensions(c,B,L,s,V,H,v,N,Delta,out,stats):
    r0,m,Z=out
    cap=height_bound(s,H,v,N,Delta)
    T=list(traces(c))
    while 4*(T[-1]-2)<=Delta*cap*cap:
        T.append(T[1]*T[-1]-T[-2])
    for n,t in enumerate(T):
        if not n or 4*(t-2)>Delta*cap*cap:
            continue
        stats['max index']=max(n,stats['max index'])
        j=isqrt((4*t-8)//Delta)
        if Delta*j*j!=4*t-8 or (j-r0)%m:
            continue
        if not square(Q(t+2,B)) or not square(Q(t*t-4,c)):
            continue
        k=Q(isqrt((t+2)//B),s)
        if k%L or (t-2)%(L//2):
            continue
        k=int(k)
        stats['height']+=1
        if any(x+y*j<0 for x,y in Z.values()):
            continue
        tr=tuple(2*a+b*j/(2*s) for a,b in zip(H,v))
        nm=tuple(a*a+a*b*j/(2*s)-b*b/(s*N) for a,b in zip(H,v))
        if any(x%1 or x<0 for x in tr):
            continue
        if any(y%1 or not y or k*k*B%y for y in nm):
            continue
        if any(not square(Q(x*x-4*y,c)) for x,y in zip(tr,nm)):
            continue
        stats['norms']+=1
        yield n,k,j,tuple(map(int,tr)),tuple(map(int,nm))


def actions(V,r,Z):
    neg=(1,-1,0,0,0)

    def value(i,a,b):
        x,y=Z[tuple(sorted((i,a,b)))]
        return x+y*r
    for i in range(1,5):
        if value(i,3,4)%2 or (value(i,3,3)-V[0][2][i])%2 or (value(i,4,4)-neg[i])%2:
            return False
    return True


def organize(c,n,k,tr,nm,V):
    # Order the two fixed positions by increasing trace.
    assert tr[3]!=tr[4] and all(d==1 for f,d,a,b in V)
    order=(1,2,3,4) if tr[3]<tr[4] else (1,2,4,3)
    data=tuple((tr[i],nm[i]) for i in order)
    rows=tuple(sorted((f,)+tuple(a[i] for i in order) for f,d,a,b in V))
    return (c,n,k,data,rows)


def search():
    from tristatic import spectra
    cnt=Counter()
    output=set()
    for c,B,f,l,h,L,A,d in spectra(cnt):
        s=Q(A,L)
        for V,H,v,N,Delta in frames(f,l,h,d):
            if sf(Delta)!=sf(c*B):
                continue
            cnt['planes']+=1
            if sum(k for x,k in zip(v,P) if x)==1:
                continue
            out=products(V,s,H,v,N,l%4!=0)
            if not out:
                continue
            cnt['products']+=1
            for n,k,r,tr,nm in dimensions(c,B,L,s,V,H,v,N,Delta,out,cnt):
                if actions(V,r,out[2]):
                    cnt['actions']+=1
                    output.add(organize(c,n,k,tr,nm,V))
    return cnt,sorted(output)


def run():
    cnt,output=search()
    print("Two fixed points, shared negative four, static rows",sorted(cnt.items()))
    for z in output:
        print("Positive rows",z)


if __name__=="__main__":
    run()
