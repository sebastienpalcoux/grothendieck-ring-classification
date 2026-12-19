"""Local partners for a rational prime codegree in the quartic case."""
from functools import cache
from math import isqrt,gcd
from fractions import Fraction as Q
from collections import Counter
from itertools import product, combinations
from quartic_field import quadratic_rays
from quartic import root
from octthird import joint,R
from quarticthird import high,H2,ERR,indicators,pair_indicators,moment_box,feasible,prices


def quadratic(ds):
    return ds if ds[1]!=ds[2] else ds[:1]


def half(p):
    for ph in high():
        ds=tuple(c[0] for c in ph)
        if sum(d%p==0 for d in ds)==2 and any(
                pow(d,(p-1)//2,p)==1 for d in quadratic(ds)):
            yield ds,ph


def sq(n):
    return n==isqrt(n)**2


def disc(ds,n,rational_mass=None):
    if sq(n):
        return True
    if ds[1]==ds[2]:
        return sq(2*n)
    # Among the fields at five and seven the only biquadratic
    # one totally ramified at two is (8,28,56).
    if ds!=(8,28,56) or not sq(2*n):
        return False
    return rational_mass is None or rational_mass.denominator%4!=0


@cache
def rays(p,d):
    out=[]
    if d==0:
        for g in range(2*p,201,p*p):
            out.append((g,2*g,0,g*g))
    else:
        for v,X,Y,r in quadratic_rays(d,2001,1):
            if Y==0 or v%p==0:
                continue
            for m in range(p,min(4000//X,100*X//v)+1,p):
                T,B,N=m*X,m*Y,m*m*v
                if (T//p-4)%p or d*B*B>(4000-T)**2 or T%d or T<2*d:
                    continue
                if 4*N<5*T or 2*d*d*B*B>N*N:
                    continue
                out.append((m,T,B,N))
    return out


@cache
def choices(d,m,T,B,N):
    out=[]
    if d==0:
        return [(a,0,Q(a,m),0) for a in indicators(m,2)]
    for a,b,v,y in pair_indicators(d,T,B,N):
        if (T-a)%2 or (T//d-b)%2:
            continue
        if N%2:
            if d%8==1 and (a,b)!=(2,0):
                continue
            if d%8==5 and (N*a,N*b)!=(T*T-2*N,T*B):
                continue
        out.append((a,b,v,y))
    return out


def small(p,H):
    for h in range(4,11):
        lo=1-Q(1,p)-Q(1,h)-Q(1,100)
        hi=1-Q(1,p)-(Q(1,h) if h<10 else 0)
        L=lo*lo+Q(4,p*p)+(Q(4,h*h) if h<10 else 0)
        if h==10:assert 4*lo>H+ERR
        else:
            box=moment_box(lo,hi,1,1,L)
            assert not box or 4*lo+box[2]>H+ERR


def stronger(ph,s,q,G,low):
    c=Q(sum(joint(*t,70,14,20) for t in ph),20*R)
    return all((a*s+b*q)/20+low<=Q(4,G)+z+ERR for a,b,z in prices(ph)+[(70,14,c)])


def enumerate_double(p):
    H=Q(2524 if p==5 else 2705,1000)
    small(p,H)
    C=Counter()
    rec=[]
    for ds,ph in half(p):
        C["fields"]+=1
        costs=[root(H2(t,4,1)) for t in ph]
        assert sum(costs)<H
        if ds[1]!=ds[2] and ds!=(8,28,56):
            assert any(t%2 for t in ds)
        if ds[1]==ds[2]:
            assert ds==(8,112,112)
        assert H+(root(Q(3,2))-1)*max(costs)+1+Q(5,p)+Q(132,1000)+ERR<5
        for d in [0]+[d for d in quadratic(ds) if d%p==0]:
            for m,T,B,N in rays(p,d):
                u=Q(T,N)
                s0=1-Q(1,p)-u
                x=Q(B,N)
                L0=Q(4,p*p)+2*u*u
                # h >= 400 or 4<=h<400
                if d==0:
                    discs=[k for k in range(p,m+1,p) if 2*m%k==0 and k%4!=2]
                    if not discs:continue
                else:discs=[d]
                for h in range(4,401):
                    tail=h==400
                    if not tail and (h%p==0 or not any(disc(ds,z*h*N*p) for z in discs)):
                        continue
                    lo=s0-Q(1,h)
                    hi=s0 if tail else lo
                    L=lo*lo+L0+(0 if tail else Q(4,h*h))
                    G=8 if h in (4,6) else 7
                    box=moment_box(lo,hi,1,1,L)
                    if not box or not feasible(ph,box,G):continue
                    C['profiles']+=1
                    for a,b,v,y in choices(d,m,T,B,N):
                        if not tail and gcd(m,h)==1 and v>2*u-Q(1,p):
                            continue
                        for j in ([0] if tail else indicators(h,1)):
                            q=1-Q(1,p)-v-Q(j,h)
                            box=moment_box(lo,hi,q,root(Q(8,h)) if tail else 0,L)
                            if not box or not feasible(ph,box,G,d,x,y):continue
                            C['indicators']+=1
                            if not tail and m%3 and (h%3 or gcd(h,m)==1):
                                low=lo if h%3 else lo-Q(j,2*h)
                                if not stronger(ph,lo,q,G,low):continue
                            rec.append((ds,d,m,T,B,h,a,b,j))
    return C,rec


def check_seven(ph,u,v,L,G,active,d=0,x=0,y=0):
    s=Q(5,7)-u
    q=Q(5,7)-v
    box=moment_box(s,s,q,0,L)
    if not box or not (0<=v<=2*u) or not feasible(ph,box,G,d,x,y):
        return False
    low=s+max(2*v-4*u,-v/2) if active else s
    if not stronger(ph,s,q,G,low):
        return False
    return True


def seven_two():
    out=[]
    for ds,ph in half(7):
        for k in range(4,31):
            if k%7==0 or k==5:
                continue
            for h in range(k,161):
                if h%7==0 or h==5 or k==h==4:
                    continue
                u=Q(1,k)+Q(1,h)
                s=Q(5,7)-u
                L=s*s+Q(8,49)+Q(4,k*k)+(0 if h==160 else Q(4,h*h))
                G=8 if k in (4,6) else 7
                if h==160:
                    for j in indicators(k,1):
                        box=moment_box(s,s+Q(1,h),Q(5,7)-Q(j,k),root(Q(8,h)),L)
                        if box and feasible(ph,box,G):
                            out.append((ds,'tail',k,h,j))
                    continue
                if disc(ds,k*h,s) and not k==h==6:
                    for a,b in product(indicators(k,1),indicators(h,1)):
                        v=Q(a,k)+Q(b,h)
                        if check_seven(ph,u,v,L,G,not (k*h)%3):
                            out.append((ds,'singles',k,h,a,b))
                if k==h and k%4==0 and (sq(k//4) or disc(ds,2,s)):
                    for a in indicators(k,2):
                        if check_seven(ph,u,Q(a,k),L,7,k%3==0):
                            out.append((ds,'common',k,a))
        for d in quadratic(ds):
            for n,X,Y,r in quadratic_rays(d,2001,1):
                if not Y or not disc(ds,n*d):
                    continue
                for m in range(1,min(4000//X,20*X//n)+1):
                    T,B,N=m*X,m*Y,n*m*m
                    if m%7==0 or d*B*B>(4000-T)**2 or T%d or T<2*d:
                        continue
                    if 4*N<5*T or 2*d*d*B*B>N*N:
                        continue
                    u=Q(T,N)
                    s=Q(5,7)-u
                    L=s*s+Q(8,49)+2*u*u
                    if not moment_box(s,s,1,1,L):continue
                    for a,b,v,y in choices(d,m,T,B,N):
                        if check_seven(ph,u,v,L,8 if T==3*d else 7,not m%3,d,Q(B,N),y):
                            out.append((ds,d,m,T,B,a,b))
    return out

def base_second(s,S,L):
    if S<Q(1,4) or 2*L>1+S:return Q(2)
    return max(2*s-1,1-2*S,3*L-1-S,4*s-3+2*(1-S)**2/(1-L))


def short_pairs(ds,ph):
    # two positions h,k outside the seven and g>=56
    for k in range(4,16):
        if k%7==0 or k==5:
            continue
        for h in range(k,101):
            if h%7==0 or h==5 or h==k==4:continue
            u=Q(1,k)+Q(1,h)
            du=Q(1,h) if h==100 else Q(0)
            L=Q(4,k*k)+(0 if du else Q(4,h*h))
            w=Q(6,7)-u
            s=w-Q(1,56)
            if 4*s+base_second(s,w+du,s*s+Q(4,49)+L)>Q(2706,1000):continue
            G=8 if k in (4,6) else 7
            if not (k==h==6):
                for a,b in product(indicators(k,1),[0] if du else indicators(h,1)):
                    yield w,w+du,Q(a,k)+Q(b,h),du,L,G,k*h,0,0,0,(k,h,a,b)
            if k==h:
                for delta in range(3,k+1):
                    if (2*k)%delta or delta%4==2:continue
                    for a in indicators(k,2):
                        yield w,w,Q(a,k),0,L,7,delta,0,0,0,(k,h,delta,a)
    for d in quadratic(ds):
        for n,X,Y,r in quadratic_rays(d,2001,1):
            if not Y:continue
            for m in range(1,min(4000//X,10*X//n)+1):
                T,B,N=m*X,m*Y,n*m*m
                if m%7==0 or d*B*B>(4000-T)**2 or T%d or T<2*d:continue
                if 4*N<5*T or 2*d*d*B*B>N*N:continue
                u=Q(T,N)
                w=Q(6,7)-u
                s=w-Q(1,56)
                L=2*u*u
                if 4*s+base_second(s,w,s*s+Q(4,49)+L)>Q(2706,1000):continue
                for a,b,v,y in choices(d,m,T,B,N):
                    yield w,w,v,0,L,8 if T==3*d else 7,d*n,d,Q(B,N),y,(d,T,B,a,b)


def test_large():
    C=Counter()
    out=[]
    for ds,ph in half(7):
        for w,W,v,du,L,G,delta,d,x,y,P in short_pairs(ds,ph):
            C['pairs']+=1
            for i in range(9):
                g=7+49*2**i
                g1=g*2-7
                s=w-Q(1,g)
                S=W-(Q(1,g1) if g<12551 else 0)
                r=Q(6,7)-v
                K=s*s+Q(4,49)+L
                box=moment_box(s,S,r,root(8*(Q(1,g)+du)),K)
                if not box or not feasible(ph,box,G,d,x,y): continue
                C['interval']+=1
                if g>=12551 or du:
                    out.append((ds,P,g,'tail'))
                    continue
                for t in range(g,g1,49):
                    s=w-Q(1,t)
                    if not disc(ds,delta*7*t,None if d else s):continue
                    K=s*s+Q(4,49)+L+Q(4,t*t)
                    for j in indicators(t,1):
                        q=r-Q(j,t)
                        box=moment_box(s,s,q,0,K)
                        if not box or not feasible(ph,box,G,d,x,y):continue
                        out.append((ds,P,t,j))
    return C,out


def tails(n,m):
    if n==0:
        if m==0:
            yield ()
        return
    for t in range(-isqrt(m),isqrt(m)+1):
        for u in tails(n-1,m-t*t):
            yield (t,)+u


def dot(v,w):
    return sum(a*b for a,b in zip(v,w))


def frames(j):
    M=(-1,0,0,0,0,1,1)
    A=[v for v in tails(7,6) if not sum(v) and dot(v,M)==-1]
    S=set()
    for J in tails(7,4):
        if sum(J)!=j or dot(J,M) or 2 in J or -2 in J:
            continue
        for X,Y in combinations([v for v in A if not dot(v,J)],2):
            if dot(X,Y)!=-1:
                continue
            F=min(tuple(sorted(zip(M,I,x,y))) for x,y in [(X,Y),(Y,X)]
                  for I in (J,tuple(-t for t in J)))
            S.add(F)
    return S


def det(cols):
    if len(cols)==1:
        return cols[0][0]
    return sum((-1)**j*c[0]*det([v[1:] for i,v in enumerate(cols) if i!=j])
               for j,c in enumerate(cols))


def min_norm(F):
    # A vertex has three signed coordinates prescribed.
    L=[]
    for I in combinations(range(7),3):
        B=[F[i] for i in range(7) if i not in I]
        d=abs(det(B))
        if not d:
            continue
        for signs in product((-1,1),repeat=3):
            w=tuple(sum(a*F[i][r] for a,i in zip(signs,I)) for r in range(4))
            u=[abs(det(B[:i]+[w]+B[i+1:])) for i in range(4)]
            if min(u)>=d:
                L.append(3+Q(sum(u),d))
    return min(L)


def final_bounds():
    ph,=[p for ds,p in half(7) if ds==(8,28,56)]
    c=Q(sum(joint(*t,3,1,1) for t in ph),R)
    s=Q(5,7)-Q(1,4)-Q(1,9)
    q=Q(5,7)-Q(1,9)
    L=s*s+Q(8,49)+Q(1,4)+Q(4,81)
    low=12*L-5*s-3*q-3
    assert 3*s+q+low-c>4*Q(101,1000)+ERR
    s=Q(5,7)-Q(1,4)
    q=Q(5,7)-Q(1,2)
    assert 4*s+q-c>4*Q(85,1000)+ERR
    t=[]
    for j in (0,2):
        nums=sorted(min_norm(M) for M in frames(j))
        assert min(nums)>=Q(19,2)
        t.append((j,len(nums),str(min(nums))))
    return t


def run():
    for p in (5,7):
        C,bad=enumerate_double(p)
        print("Quartic prime, two places, quadratic partner",p,
              C["fields"],C["profiles"],C["indicators"])
        assert not bad
    for ph in high():
        ds=tuple(q[0] for q in ph)
        if ds!=(8,16,16) and all(d%7 for d in ds) and all(
                pow(d,3,7)==1 for d in quadratic(ds)):
            assert sum(root(H2(q,2,1)) for q in ph)+ERR<Q(9,7)
    C,bad=test_large()
    print("  larger rational partner at seven",C['pairs'],C['interval'])
    assert not bad
    D=seven_two()
    print("  repeated seven, positions after the scalar tests",D)
    ds=(8,28,56)
    assert D==[(ds,'singles',4,9,0,1),(ds,'singles',8,8,2,2),
               (ds,8,8,32,8,8,2)]
    print("  indicator on J, frames and minimum one-norm",final_bounds())


if __name__=='__main__':
    run()
