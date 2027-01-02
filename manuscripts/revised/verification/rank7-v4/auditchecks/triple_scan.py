"""Section 14.5, three conjugate pairs. Independent indices and plane rows.
Arithmetic in the integral basis via (trace, radical coefficient). The
off-Perron case runs with *no* Frobenius tests on simple dimensions.
Comparison with the supplied scripts comes only after each enumeration.
"""
from math import gcd,lcm,prod,isqrt
from functools import cache
from fractions import Fraction as Q
from collections import Counter
from pathlib import Path
import sys
if not __debug__:raise RuntimeError("Enable assertions")
sys.path.insert(0,str(Path(__file__).resolve().parent))
import pair_sweep as sw
from pair_sweep import TC,issquare
import pair_end as pe
import three as target
from q_one import profiles as expected_profiles
@cache
def rec(c,j,k):
    T,C,B=TC(c,j)
    y=isqrt((T-2)*B//c)
    assert y*y*c==B*(T-2)
    return B*C*k,y*k,B*k*k,C
def inside(c,x,t):
    a,b,_,_=x
    return a<2*t and (2*t-a)**2>c*b*b
def gt(c,x,y):
    a=x[0]-y[0]
    b=x[1]-y[1]
    if b>0:return a>=0 or c*b*b>a*a
    return a>0 and a*a>c*b*b
def divides(c,x,y):
    # y|x iff x/y integral, by trace and norm
    return x[2]%y[2]==0 and (x[0]*y[0]-c*x[1]*y[1])%(2*y[2])==0
@cache
def entries(t):
    out=[]
    j=1
    while TC(5,j)[0]<t:
        T,C,B=TC(5,j)
        for k in range(C+1,(2*t)//(B*C)+1):
            x=rec(5,j,k)
            if x[2]%5 or (j,k)==(1,2) or not inside(5,x,t):continue
            if x[1]*5>=x[2]:continue
            out.append((j,k,x))
        j+=1
    return out
def profiles():
    fives=set()
    for f in range(4,512):
        if not (issquare(f) or issquare(5*f)): continue
        for j,k,g in entries(144):
            for i,h,a in entries(22500 if f<16 else 512):
                if gt(5,g,a):continue
                L=lcm(f,k,h)
                M=L-L//f-L//k*g[3]-L//h*a[3]
                if M<=0:continue
                e0=L*(5*g[1])//g[2]
                e1=L*(5*a[1])//a[2]
                assert e0*g[2]==L*5*g[1] and e1*a[2]==L*5*a[1]
                if 5*max(0,M*a[0]-4*L)**2>(L*L-e0*e0-e1*e1)*a[0]**2:continue
                fives.add((5,f,j,k,i,h,Q(M,L)))
    assert len(fives)==18384
    assert fives=={(5,f,j,k,i,h,Q(M,L)) for f,j,k,i,h,L,M,r in expected_profiles()}
    print('Quadratic discriminant 5. Bounded profiles:',len(fives))
    yield from sorted(fives)
    eights=[]
    for a in range(2,17,2):
        for b in range(a,17,2):
            s=Q(3,4)-Q(2,a)-Q(2,b)
            if s>0 and 8*s*s/9+Q(2,a*a)+Q(2,b*b)<=Q(1,8):eights.append((8,4,1,a,1,b,s))
    assert len(eights)==5
    yield from eights
def bound(c,f,j,k,i,h):
    g,a=rec(c,j,k),rec(c,i,h)
    L=lcm(f,g[2]//k,a[2]//h)
    R=f*g[2]*a[2]//(c*c)
    U=gcd(R,L*L)
    assert R*c*c==f*g[2]*a[2]
    return L,R,U
def moments(c,f,x,y,z):
    A=pe.Ring(c)
    # Current ratio powers times reciprocal. Compute the six traces
    # directly in Q[sqrt(c)] rather than by the B_m recurrence.
    w=[]
    for a,b,_,_ in (x,y,z):
        d=(Q(a,2),Q(b,2))
        dn=(Q(a,2),Q(-b,2))
        w.append([A.inv(d),A.mul(d,A.inv(dn))])
    for l in range(1,7):
        t=Q(1,f)
        for v in w:
            v[0]=A.mul(v[0],v[1])
            t+=2*v[0][0]
        if t%1:return False
    return True
def enumerate_spectra():
    out=[]
    maxT=0
    for c,f,j,k,i,h,s in profiles():
        G,H=rec(c,j,k),rec(c,i,h)
        L,R,U=bound(c,f,j,k,i,h)
        M=int(s*lcm(f,k,h))
        assert M==s*lcm(f,k,h)
        # Distinct upper bounds and disjoint rules for the two branches.
        top=2+U**5
        alt=5*M*M-2 if c==5 else 0
        maxT=max(maxT,top)
        n=0
        p,q=s.as_integer_ratio()
        den=G[2]**2*H[2]**2
        gap=den-c*c*(G[1]**2*H[2]**2+H[1]**2*G[2]**2)
        assert gap>=0
        while True:
            n+=1
            T,C,B=TC(c,n)
            if T>max(top,alt):break
            d,r=divmod(C*q,p)
            if r or d*d*B%c: continue
            if c*(T-2)*p*p*den>gap*q*q*(T+2):continue
            D=rec(c,n,d)
            if c==5 and not gt(c,D,H):continue
            if (j,k)!=(i,h) and not issquare(f*D[2]*G[2]*H[2]*c):continue
            F=(2*f,0,f*f,0)
            for b,E in enumerate((D,G,H)):
                pu=b==0
                if T>(top if pu else alt):continue
                if not all(divides(c,E,Z) for Z in (F,D,G,H)):continue
                if c==5 and not moments(c,f,D,G,H):continue
                out.append(((c,f,j,k,i,h,n,s,T),pu))
    supplied=list(target.five(Counter()))+list(target.eight())
    assert Counter(out)==Counter(supplied),(Counter(out)-Counter(supplied),Counter(supplied)-Counter(out))
    for k in ((5,True),(5,False),(8,True)):
        subset=[a for a,b in out if (a[0],b)==k]
        print(k,'indices',len(subset),'max n',max(a[6] for a in subset))
        if k==(5,False):
            for a in subset:print('  E off the Perron pair',a)
    return out
def planes(spec,pu):
    c,f,j,k,i,h,n,s,T=spec
    L,R,U=bound(c,f,j,k,i,h)
    sols=[]
    for D in sw.divs(U):
        if D%s.denominator: continue
        if not issquare(R//D) and not ((j,k)==(i,h) and issquare(c*(R//D))):continue
        B=int(D*s)
        if not issquare((T-2)*D):continue
        q,r=divmod((T+2)*D,c*B*B)
        if r or not issquare(q):continue
        w=isqrt((T-2)*D)
        P=(T+2)*D*D//(B*B)
        for row in sw.solutions(s,B,D,L,w,P,positive=pu):
            v=(0,)+tuple(t[0] for t in row)
            a=(Q(1),)+tuple(Q(t[1],B) for t in row)
            sols.append((a,v,Q(w,B)))
    archived=list(target.mixed(spec,pu,Counter()))
    assert Counter(sols)==Counter(archived),(spec,pu,len(sols),len(archived))
    return sols
def qrow(c,j,k,m,A):
    # Write the row sum as p+theta*y with theta=(epsilon+sqrt(c))/2.
    # Solve for its two squared lengths and inner product from the trace,
    # radical coefficient and conjugate orthogonality. Search the spheres.
    eps=c%2
    tr,y0,_,_=rec(c,j,k)
    yy,rem=divmod(m*tr,c)
    assert not rem
    py,rem=divmod(m*y0-eps*yy,2)
    assert not rem
    pp,rem=divmod((c-eps)*yy,4)
    pp-=eps*py
    assert not rem
    for y in pe.sphere(A,yy,0):
        aux=(-py,)+tuple(m*x for x in y[1:])
        for p in pe.sphere(A+(aux,),pp,m):
            assert pe.dot(p,y)==py
            yield p,y
def qlayer(c,p,y,m,G):
    V=[(Q(2*a+(c%2)*b,2*m),Q(b,2*m)) for a,b in zip(p,y)]
    A=pe.Ring(c)
    f=A.unit(V)
    assert f==(Q(G[0],2*m),Q(G[1],2*m))
    W,vals=A.layer(V)
    diag=[2*A.mul(x,u)[0] for x,u in zip(V,W)]
    assert sum(diag)==2
    return vals,diag
def validate(spec,pu,tup,stats):
    c,f,j,k,i,h,n,s,T=spec
    a,v,t=tup
    m=1+int((j,k)==(i,h))
    G,H=rec(c,j,k),rec(c,i,h)
    A=(pe.primitive(a),v)
    # Explicit permutations within the repeated dimension coordinates.
    X={tuple(sorted(zip(a,v,r))):r for r in pe.sphere(A,f,1)}
    reported={tuple(sorted(zip(a,v,r[0]))) for r, in target.partial(((f,0),),a,v)}
    assert set(X)==reported
    for x in X.values():
        stats['lambda']+=1
        M=A+(x,)
        for P in qrow(c,j,k,m,M):
            p,y=P
            if m==2:
                stats['aggregate']+=1
                lines=[l for l in pe.I if not v[l] and a[l]==1]
                assert len(lines)<=4
                if any(y[l] for l in lines):
                    stats['lines']+=1
                    continue
            else:stats['G']+=1
            _,tr0=pe.layer(c,v,a,s,t)
            trG,diag=qlayer(c,p,y,m,G)
            def base(ix):
                return tr0[ix]+trG[ix]+Q(prod(x[t] for t in ix),f)
            if m==2:
                J=[l for l in pe.I if s*a[l]**2+Q(v[l]**2,pe.dot(v,v))+Q(x[l]**2,f)+diag[l]==1]
                assert J==[0,5,6]
                bad=[(tri,base(tri)) for tri in pe.TRI if sum(l in J for l in tri)>=2 and base(tri)%1]
                assert bad
                print('Repeated aggregate',j,k,n,bad[0])
                stats['fractional']+=1
            else:
                for X2,Y2 in qrow(c,i,h,1,M+(p,y)):
                    stats['H']+=1
                    trH,_=qlayer(c,X2,Y2,1,H)
                    vals=[base(ix)+trH[ix] for ix in pe.TRI]
                    assert any(x%1 or x<0 for x in vals)
                    if any(x%1 for x in vals): stats['fractional']+=1
                    else:stats['negative_only']+=1

def main():
    stats={(5,True):Counter(),(5,False):Counter(),(8,True):Counter()}
    tally=Counter()
    for spec,pu in enumerate_spectra():
        p=planes(spec,pu)
        tally[spec[0],pu]+=len(p)
        for sol in p:validate(spec,pu,sol,stats[spec[0],pu])
    print('Terminal tensor checks',stats)
    assert [(v['lambda'],v['H'],v['aggregate']) for v in stats.values()]==[(285,198,15),(2922,210,0),(3,0,0)]
    print('Mixed dimension rows by conductor and positive flag',tally)
    assert tally=={(5,True):242,(5,False):13258,(8,True):1}
if __name__=='__main__':main()
