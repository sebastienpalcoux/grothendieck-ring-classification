"""Positive cubic dimension and a second cubic orbit of codegrees."""
from collections import Counter
from math import gcd, isqrt

from cubic import Cubic, divisors
from cubicsmall import adj, det, dot, ellipsoid, gramlists, outer, psd, sub
from cubictails import mat, companion, scale


def spectra(c):
    K = Cubic(c)
    limit = 1<<19
    companions = list(companion(K,limit,22))
    counts = Counter()
    for Z,A,B,C,gz,n in K.shapes(512,1<<22,True):
        counts['Z'] += 1
        for x in divisors(gz):      # x = L/M
            if A>=x*(1<<22):
                continue
            t = tuple(i//x for i in n)
            for W,R,S,T,r in companions:
                if (x*R+A)*S>=3*x*limit*T:
                    continue
                mu = gcd(*(a+b for a,b in zip(t,r)))
                if x*mu<=A+x*R:
                    continue
                for M in divisors(mu):
                    L = M*x
                    if not A+x*R<L<=2*(A+x*R) or M*S>=3*limit*T:
                        continue
                    if L%2 or L**3%(C*c*c) or M**3%(T*c*c) or x**3*T%C:
                        continue
                    if c*(A*A-3*B+x*x*(R*R-3*S))>L*L:
                        continue
                    if L**2*(L-A)<5*C*c*c or M**3<4*c*c*T:
                        continue
                    if T*limit**3-M*S*limit**2+M*M*R*limit-M**3<=0:
                        continue
                    counts['scale'] += 1
                    delta = K.p if C>1 else 1
                    left = L-A-x*R
                    for f in divisors(L//delta):
                        if f<4 or f==5 or not L//f<left<=2*(L//f):
                            continue
                        q = left-L//f
                        if L%q or q%delta:
                            continue
                        g = L//q
                        if g==5 or (f==4 and g%4==0 and g%8):
                            continue
                        if (f%4==2)!=(g%4==2):
                            continue
                        if Z==W and L==M:
                            continue
                        a = x*C*T*f*g
                        if f!=g or f%4==2:
                            if isqrt(a)**2!=a:
                                continue
                        if f==g==7 and isqrt(a)**2!=a and isqrt(7*a)**2!=7*a:
                            continue
                        if c==7 and W==(1,1,1) and M==14:
                            continue
                        counts['pair'] += 1
                        yield Z,L,W,M,f,g
    print("Double cubic, c, W, Z, scales, pairs",c,len(companions),
          counts['Z'],counts['scale'],counts['pair'])


def positive(v):
    # Strictly greater than one at -4451/10000 < r < -4450/10000.
    a,b,d = v
    s = [(a-1)*10**8-10000*b*j+d*k*k for j in (4450,4451) for k in (4450,4451)]
    assert min(s)>0 or max(s)<=0
    return min(s)>0


def coordinates(K,Z,L):
    v = K.adjoint(Z)
    t = K.norm(Z)
    assert all(L*x%t==0 for x in v)
    return tuple(L*x//t for x in v)


def dimensions(K,Z,L):
    P = mat(K,Z)
    d = det(P)
    assert all(x*L%d==0 for x in adj(P))
    G = sub(tuple(x*L//d for x in adj(P)),outer(K.one))
    D = coordinates(K,Z,L)
    rows = []
    for v in ellipsoid(P,L):
        if not psd(sub(G,outer(v))) or not positive(v):
            continue
        if any(x%K.norm(v) for x in K.mul(D,K.adjoint(v))):
            continue
        rows.append(v)
    rows.sort(key=lambda x:-max(map(abs,x)))
    for row in gramlists(G,rows):
        yield (K.one,)+row


def complete(K,Z,W,L,d,u,v,possible):
    # W is fixed in its sector. The row of codegree L/W is determined
    # one component at a time by its rank-three orthogonal projection.
    def expected(i,j):
        return (L*(i==j)-K.tr(K.mul(Z,K.mul(d[i],d[j])))
                -L//14*(u[i]*u[j]+7*v[i]*v[j]))

    s = K.sigma
    translates = ((s(Z),s(W)),(s(s(Z)),s(s(W))))

    def test(i,y):
        if K.tr(K.mul(W,y))!=expected(i,0):
            return False
        if K.tr(K.mul(W,K.mul(y,y)))!=expected(i,i):
            return False
        for a,b in translates:
            t = K.tr(K.mul(a,d[i]))+K.tr(K.mul(b,y))+L//7*u[i]
            if t<0 or t%L:
                return False
        return True

    E = [[K.one]]+[[t for t in possible if test(i,t)] for i in range(1,8)]

    def rec(y):
        i = len(y)
        if i==8:
            yield y
            return
        for b in E[i]:
            if all(K.tr(K.mul(W,K.mul(y[j],b)))==expected(i,j) for j in range(1,i)):
                yield from rec(y+(b,))

    if all(E):
        yield from rec((K.one,))


def triples(K,Z,W,L,d,u,v,y):
    def entry(i,j,k):
        t = K.tr(K.mul(Z,K.mul(d[i],K.mul(d[j],d[k]))))
        t += K.tr(K.mul(W,K.mul(y[i],K.mul(y[j],y[k]))))
        twist = u[i]*u[j]*u[k]-7*(u[i]*v[j]*v[k]+v[i]*u[j]*v[k]+v[i]*v[j]*u[k])
        return 28*t+L*twist

    return {(i,j,k):entry(i,j,k) for i in range(8)
            for j in range(i,8) for k in range(j,8)}


def tables(Z,L,W,M):
    K = Cubic(7)
    assert M==L
    assert (-4451)**3+10000*4451**2+2*10**8*4451-10**12>0
    assert (-4450)**3+10000*4450**2+2*10**8*4450-10**12<0
    for X in (Z,W):
        Y = coordinates(K,X,L)
        # At all needed Z the (unique) maximum of D is at this root.
        if X==Z:
            for v in (K.sigma(Y),K.sigma(K.sigma(Y))):
                assert positive(sub(Y,v))
    possible = list(ellipsoid(mat(K,W),M))
    counts = Counter()
    for d in dimensions(K,Z,L):
        counts['d'] += 1
        u = tuple((-4*K.tr(x)+3)%7-3 for x in d)
        if dot(u,u)!=14 or any(dot(u,t) for t in zip(*d)):
            continue
        pair = [i for i,j in enumerate(u) if j%2]
        if len(pair)!=2 or d[pair[0]]!=d[pair[1]]:
            continue
        v = tuple(int(j==pair[0])-int(j==pair[1]) for j in range(8))
        if min(K.tr(x)+2*b for x,b in zip(d,u))<0:
            continue
        counts['u'] += 1
        for y in complete(K,Z,W,L,d,u,v,possible):
            counts['tables'] += 1
            N = triples(K,Z,W,L,d,u,v,y)
            if any(t%(28*L) for t in N.values()):
                continue
            counts['integral'] += 1
            if min(N.values())<0:
                continue
            counts['positive'] += 1
            S = {0,4,5,6,7}
            assert set(pair)<S
            assert all(not t for indices,t in N.items()
                       if sum(i in S for i in indices)==2)
    print("Double cubic, tables",Z,[counts[i] for i in
          ("d","u","tables","integral","positive")])


def last(Z,L,W,M):
    K = Cubic(7)
    s = K.sigma  # inverse Frobenius at two
    assert s(s(K.r))==sub(K.U,scale(2,K.one))
    assert any(x%2 for x in sub(Z,s(Z)))
    assert L==169*M and M==14
    matched = [U for U in (W,s(W),s(s(W)))
               if all((a+169*b)%2==0 for a,b in zip(Z,U))]
    assert matched==[(3,-1,-1)]
    W = matched[0]
    assert all(x%2==0 for x in coordinates(K,W,M))
    v = (616,-152,-274)
    vh = K.mul(v,W)  # scaled by M
    pair = tuple(K.tr(K.mul(vh,b)) for b in (K.one,K.r,K.U))
    assert pair==scale(M,(146,-65,29))
    vp = K.tr(K.mul(K.mul(v,v),Z))  # L Tr(v^2 p)
    assert vp==6*M
    t = s(sub(Z,scale(-169,W)))
    for image,n in ((t,105*169-11),(s(t),199*169-7)):
        a = K.tr(K.mul(v,image))
        assert a==n*M and min(a%(2*L),(-a)%(2*L))**2>8*vp*L
    print("Double cubic, last dyadic match",W,"no indicator vector")


def run():
    data = [list(spectra(c)) for c in (7,9,13,19)]
    assert list(map(len,data))==[5,0,0,0]
    for i,(Z,L,W,M,f,g) in enumerate(sorted(data[0],key=lambda r:(r[1],-r[0][0]))):
        K = Cubic(7)
        print("Double cubic",i+1,Z,L,W,M,f,g)
        assert f==g==7
        a = (L//M)*K.norm(Z)*K.norm(W)
        if i<4:
            assert isqrt(7*a)**2==7*a
        else:
            assert isqrt(a)**2==a
        if i in (1,2):
            tables(Z,L,W,M)
        if i==4:
            last(Z,L,W,M)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
