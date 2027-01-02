"""Exact arithmetic for the sextic exclusion. Python >= 3.9, standard library."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import isqrt, lcm, prod

if not __debug__:
    raise RuntimeError("Run without -O. The checks include assertions.")
M = 10**12
cache = lru_cache(None)
def down(x):
    return F(x*M//1,M)
def up(x):
    return -down(-x)
@cache
def root(x):
    """Upper bound, also used with rational inputs below 1."""
    return F(isqrt(x*M*M//1)+1,M)
@cache
def fac(n):
    p, result = 2, {}
    while p*p <= n:
        while n%p == 0:
            n //= p
            result[p] = result.get(p,0)+1
        p += 1
    if n > 1: result[n] = 1
    return result
def v(n,p):
    return fac(n).get(p,0)
def sf(n):
    return prod(p for p,t in fac(n).items() if t%2)
def delta(a,b):
    return a*b*b*lcm(a,b)**2
def quadratic(a):
    n = a if a%4 == 1 else (a//4 if a%16 in (8,12) else 0)
    return n and sf(n)==n
def cubic(b):
    return all(t==1 and p%3==1 or (p,t)==(3,2) for p,t in fac(b).items())
def norm_test(a,h,p):
    i,j = v(a,p),v(h,p)
    x,y = a//p**i,-h//p**j
    return pow((-1)**(i*j)*x**j*y**i,(p-1)//2,p)==1
def local(a,b,h):
    if a%sf(h) or h%2==0 and max(fac(h))>3: return False
    t = v(h,2)
    inert=(b==9 or len(fac(b))==1 and pow(2,(b-1)//3,b)!=1)
    if v(a,2)==3 and (t>=3 or t==1 and inert): return False
    if t>4 and sf(h)==1 and a%8==5 and inert: return False
    if t>=3 and t%2: return False
    if a%3==0 and b%3 and t%2==0: return False
    for p,w in fac(h).items():
        if p==2: continue
        if p>=5 and w%2 and p%3!=1: return False
        if p==3 and a%3==0:
            if w%2==0: return False
        else:
            i = v(a,p)+w
            if i%2 or pow(a*h//p**i,(p-1)//2,p)!=1: return False
        if p==3 and a%3==1: return False
    return all(norm_test(a,h,p) for p in set(fac(a))|set(fac(h)) if p!=2)

# Modes in order 3,2,1. For a composite cubic conductor try both
# possibilities for the image of 2, including the split one.
def modes(a,b):
    ta = 0 if a%8==1 else 3
    choices = (0,2) if len(fac(b))>1 else (
        2 if b==9 or pow(2,(b-1)//3,b)!=1 else 0,)
    for tb in choices:
        yield ((a,ta),(b,tb),(lcm(a,b),ta-tb))

# A complex number is given by terms (coefficient, power of exp(pi*i/3)).
def sq(*terms):
    x = sum(c*(1,0,-1,-1,0,1)[k%6] for c,k in terms)
    y = sum(c*(0,1,1,0,-1,-1)[k%6] for c,k in terms)
    return x*x+x*y+y*y
def hull(x,k,z):
    """Maximum of x*sqrt(h)+k*h+z*(1-h), 0<=h<=1."""
    return x+k if x>=2*(z-k) else z+x*x/(4*(z-k))
@cache
def support(d,l,kind,A=0,B=0,C=0,j=0,R=0,Y=0,shift=False):
    rt = root(F(1,d))
    if kind=='p': return root(F(1+(d%2==0),d))
    if kind=='q': return rt*(1+(d%2==0))
    if kind=='pure': return rt
    if kind=='pair':
        if d%2==0: return rt*max(A,2*B)
        return up(rt*root(max(sq((u,0),(B,l)) for u in (A,-F(A,2),0))))
    assert kind=='joint'
    x = sq((A,0),(-int(shift),j))
    u = ((B,0),(R,j))
    w = ((C,l),(Y,j+l))
    if d%2==0:
        X,K,Z = root(2*x),F(0),2*root(max(sq(*u),sq(*w)))
    else:
        X,K = root(x),root(sq(*u,*w))
        Z = root(max(sq(*u,*[(-c,j) for c,j in w]),sq(*w)))
    return up(rt*hull(X,K,Z))
@cache
def errors(m,kind,*args):
    x,y,z = [support(*pair,kind,*args) for pair in m]
    a = x+2*y+2*z
    b = max(2*(y+root(3)*z),2*(x+y+z),4*y)
    c = max(3*x,x+4*z,x+2*root(3)*y+2*z)
    return a,b,c,b,a,F(0)
def invert(x,k):
    return F(0) if x<=0 else down((2*x/(root(6)+root(6+4*k*x)))**2)
def mass(n):
    return 1-F(1,n)
@cache
def endpoints(m,g,Q,N,pure=False,steps=6):
    E = errors(m,'pure' if pure else 'q')
    V = errors(m,'pair',2,1) if pure else errors(m,'joint',0,1,1)
    k,t = 1+pure,mass(g)
    lower = [max((j*t-e)/6,invert((j*(k*t+Q)-w)/6,k+1))
             for j,(e,w) in enumerate(zip(E,V),1)]
    h = F(1,g)
    for _ in range(steps):
        W = [F(0)]
        for j in range(1,6):
            W.append(max(W[-1],j*lower[j]/(j+1),lower[j]-h))
        L = sorted(x-y for x,y in zip(W[1:],W))
        if L[0]<=0 or h*prod(L)*N<=1: break
        h = up(1/(prod(L)*N))
    return h,L,lower[0]
def passes(m,f,g,Q,N,pure=False,coarse=False):
    h,L,lb = endpoints(m,g,Q,N,pure,1 if coarse else 6)
    if h<lb: return False
    s,t = mass(f),mass(g)
    if pure:
        return all(A*s+Q-errors(m,'pair',A,1)[0]<=6*((A+1)*h+root(6*h))
                   for A in (1,2,3,4))
    for A in (F(6,5),F(3,2),1,0):
        if A*s+t+Q-errors(m,'joint',A,1,1)[0]>6*((A+2)*h+root(6*h)):
            return False
    if not coarse and L[0]>0:
        u = s if f<256 else F(1)
        caps = [F(0)]+[min(u,(j*u+e)/6)
                       for j,e in enumerate(errors(m,'p')[:5],1)]
        p = sorted((max(x-y,0) for x,y in zip(caps[1:],caps)),reverse=True)
        T = 1+sum(x/z for x,z in zip(p,L))
        cut = 12 if f==256 else 6+f if f==g else 6*((g+f-1)//f)
        if T < cut: return False
    return True
def tails():
    # At b>=300, every p_i exceeds .009.
    assert mass(6)-F(1,2)-2*(1+root(2))*root(F(1,300))>F('.054')
    assert F('.009')**5*(mass(6)-F('.045'))*6*5*300**4>1
    # At a>=300 use the q bounds 2/sqrt(300), 1/sqrt(7), 2/sqrt(300).
    E=errors(((300,0),(7,2),(300,0)),'q')
    L=list(map(F,('.012','.080','.133','.180','.285')))
    for j in range(1,6):
        assert sum(L[:j]) < j*((j+1)*mass(6)-E[j])/(6*(j+1))
    h=F('.00002')
    assert h*prod(L)*6*300**3*49>1
    A=F(6,5)
    assert max(support(b,l,'joint',A,1,1) for b,l in ((7,2),(31,0),(31,2)))<F('.841')
    other=F('3.2')*root(F(1,300))
    assert hull(A*root(2),F(0),F(2))<F('3.2')
    assert F('2.5')-3*other-2*F('.841')>6*((A+2)*h+root(6*h))

def descent_five():
    # For 5q_i+4q_{i+2}+2y_i+3y_{i+2} check the three Fourier costs.
    for k in (3,2,1):
        u=((5,0),(4,2*k))
        v=((2,k),(3,3*k))
        assert max(sq(*u,*v),sq(*u,(-2,k),(-3,3*k)),sq(*v))==(196 if k==3 else 28)
    t=mass(16)
    assert (9*t+5*mass(8)-4-18*root(F(1,5)))/6>F('.127')
    q=lambda u,v:7*u+7*v+2*root(6*u)+3*root(6*v)
    s,h,r=map(F,('.0001','.000001','.0002'))
    assert max(q(s,s),q(h,r),q(r,h))<F('.127')
    m=next(modes(5,7))  # bounds also valid at b=9
    E=errors(m,'q')
    x,y,z=[root(F(1,d)) for d,_ in m]
    assert (t-max(y+root(3)*z,2*y))/3>F('.06')
    b=list(map(F,('.039','.073','.104','.156')))
    assert all((j*t-E[j-1])/(6*j)>v for j,v in enumerate(b,3))
    assert h*s*prod(b)*32**6*delta(5,7)>1
    L=[r]+list(map(F,('.119','.173','.23','.41')))
    for j in range(1,6):
        if j>1: assert ((j+1)*t-E[j])/6-h>sum(L[:j])
        assert ((min(1,(j+E[j-1])/6)-sum(L[:j]))/j)**j<3200*prod(L[:j])

def sieve():
    reduced,non,pure = set(),set(),set()
    tested = 0
    for a in range(5,300):
        if not quadratic(a): continue
        for b in range(7,300):
            if not cubic(b): continue
            tested += 1
            for m in modes(a,b):
                if not passes(m,6,6,F(2,3),6*delta(a,b),coarse=True): continue
                reduced.add((a,b))
                values = [n for n in range(6,256) if local(a,b,n)]+[256]
                for g in values:
                    Q = 1-F(2-g%2,g)
                    N = lcm(g**6,g*delta(a,b)) if g<256 else max(g**6,g*delta(a,b))
                    if (a,b,g)==(13,13,13): N = 26**6
                    for f in values:
                        if f>g or f%2 and f!=g: continue
                        if a==5 and b in (7,9) and f!=g: continue
                        if g<256 and (g%f or f%2!=g%2 or (g%6==0 and 9*f*f>g*(12*f-42))): continue
                        if passes(m,f,g,Q,N): non.add((a,b,f,g))
                        if f==g and passes(m,f,g,Q,N,True): pure.add((a,b,g))
    assert tested==3420 and len(reduced)==35
    print(tested,'conductor pairs,',len(reduced),'after the first cut')
    print('positive',sorted(pure))
    print('descent',sorted(non))
    return pure,non

def ratios():
    # A,B,C,R,Y multiply p0,q0,y0,qj,yj. The coefficient of pj is -1.
    tests = [
      (8,49,lcm(49**6,49*delta(8,7)),F('1e-7'),
          [(25,25,25,5,0)]*3+[(160,160,160,20,0),(25,25,25,5,0)]),
      (77,7,lcm(7**6,7*delta(77,7)),F('.00014'),[(14,16,12,2,0)]*5),
      (28,7,112**6,F('.000002'),
          [(3,4,4,2,2),(8,4,4,4,0),(3,7,2,F('5.5'),0),(3,4,4,2,2),(10,5,5,5,0)])]
    for a,f,N,h,tests0 in tests:
        s,m = mass(f),next(modes(a,7))
        assert endpoints(m,f,s,N)[0] < h
        for j,(A,B,C,R,Y) in enumerate(tests0,1):
            e = sum((1+(k!=3))*support(d,l,'joint',A,B,C,j*k,R,Y,True)
                    for k,(d,l) in zip((3,2,1),m))
            Z = (s*(A+B+C+R+Y-1)-e)/6-(A+B+C)*h-C*root(6*h)
            assert Z > (F('.189') if Y else F('.004'))
            if Y: assert R+Y+3*Y**2/(2*Z)<36
    assert 1+8+F(6)/F('.189')+4+F('5.5')+5 < 56
    assert not passes(next(modes(28,7)),7,7,mass(7),112**6,True)
    assert not passes(next(modes(56,7)),7,7,mass(7),8*112**6)
    print('Three coordinate-ratio tests passed')

# Periods for conductors 28 and 56. Bound |sum u_j omega^j|^2 by L.
def triples(s,L):
    R = isqrt(4*L)
    for i,j in product(range((s-R)//3,(s+R)//3+1),repeat=2):
        k = s-i-j
        if (i-j)**2+(i-k)**2+(j-k)**2<=2*L:
            yield (i,j,k)
def residue_periods(p):
    # zeta_p -> 10 modulo Phi_p(10), no primality requirement on M.
    M=(10**p-1)//9
    e=[(pow(10,2**i,M)+pow(10,(-2**i)%p,M))%M for i in range((p-1)//2)]
    return M,e

def translates(v,e):
    return tuple(sum(x*e[(i+j)%len(e)] for i,x in enumerate(v)) for j in range(len(e)))

def periods7(k,s,U,V,norms):
    """Use sum u_i = s, |U|^2 <= U, and |V|^2, |sum v_i|^2 <= V."""
    M,b=residue_periods(7)
    c=[(1-3*b[i]-b[(i+1)%3])*pow(7,-1,M)%M for i in range(3)]
    r=isqrt(V)
    B=[(w,translates(w,c)) for t in range(-r,r+1) for w in triples(t,V)]
    for u in triples(s,U):
        A=translates(u,b)
        for w,y in B:
            if prod(x*x-7*k*z*z for x,z in zip(A,y))%M in norms:
                yield u,w

def low_periods():
    exceptional=set()
    for k,m in product((1,2),range(1,7)):
        for u,w in periods7(k,6*k*m,(k*m)**2,m*m,{k**3}):
            exceptional.add((k,m,u,tuple(sorted(map(abs,w)))))
    assert exceptional=={(1,1,(2,2,2),(0,0,1))}
    print('Low seventh periods',exceptional)

def high_periods():
    P=10000
    E=(12469,-4451,-18020)
    def poly(x): return x**3+x*x*P-2*x*P**2-P**3
    assert all(poly(x)*poly(x+1)<0 for x in E)
    # Approximate P*beta_i with absolute error at most 5.
    b=tuple((P-3*E[i]-E[(i+1)%3])*isqrt(7*P**2)//(7*P) for i in range(3))
    caps=(P,36*P,4*P,11*P//2,36*P,5*P)
    count=0
    for T in (20,34,48):
        L=T*T//28
        norms={i**6 for i in range(1,T//6+1)}
        for u,w in periods7(1,T//2,L,L,norms):
            if not any(w): continue
            err=sum(map(abs,u))+5*sum(map(abs,w))
            a=[-x+(-1)**i*y for i,(x,y) in enumerate(zip(translates(u,E)*2,translates(w,b)*2))]
            if min(a)<=-err or a[0]>min(a)+2*err: continue
            if all(any(a[j]>=caps[j*s]+err for j in range(6)) for s in (1,-1)): continue
            count+=1
            c,e=sorted(a[1:])[:2]
            assert F('.46')*(c-err)+(F(6,7)-F('.460002'))*(e-err)>F(6,7)*P
    assert count==6
    print('High seventh-period candidates before the mass comparison',count)

def thirteen():
    M,e=residue_periods(13)
    total=0
    for m in range(1,11):
        if pow(m,6,13)!=12: continue
        n=5*m//6
        for a in range(-n,1):
            for tail in product(range(a,n+1),repeat=4):
                z=-a-sum(tail)
                if z<a or z>n: continue
                c=(a,*tail,z)
                if 6*sum(x*x for x in c)>5*m*m: continue
                total+=1
                assert prod(2*m-x for x in translates(c,e))%M!=1
    assert total==17293
    print('Thirteenth-period candidates before the modular norm test',total)

# The last two- and three-operator inequalities in positive degree six.
DY = ((1,1),(-F(1,2),1),(0,-1),(0,0))
TRI = ((1,1),(-F(1,3),1),(0,1))
def linear(a,b,f,tau,D,A,B,J=0,z=(),shift=0):
    s,Q = mass(f),1-F(tau,f)
    A,B = F(A),F(B)
    z = tuple(map(F,z))
    p = [A]+[-t*t for t in z]
    y = [B]+[2*t for t in z]
    if shift: p = [A]+[int(j==shift) for j in range(1,6)]
    c = (sum(p)+J)*s+sum(y)*Q
    for k,d in zip((3,2,1),(a,b,lcm(a,b))):
        L = -1 if b==7 else (4 if a==13 else 1)
        ternary = ((1,1),) if b==7 and k==3 else TRI
        ramified = d%3==0
        choices = [9*J*J] if ramified else []
        for (u,v),(r,t) in product(DY,ternary):
            terms = [(u*r*w,j*k) for j,w in enumerate(p)]
            terms += [(v*r*w,(j+1)*k) for j,w in enumerate(y)]
            if not ramified: terms.append((u*t*J,k*L))
            choices.append(sq(*terms))
        c -= (1+(k!=3))*root(F(max(choices),d))
    return c/6-A/D-B*root(F(7,D))

def positive():
    for a,b,f,D in ((5,7,16,5*10**9),(5,9,16,5*10**9),
                    (13,13,13,4*10**8),(13,13,16,4*10**8),
                    (5,7,121,10**6*121**2)):
        modes0=next(modes(a,b))
        N=((2*f)**6 if f==16 else f**6)*delta(a,b) if f!=13 else 143**6
        tau=1 if f%2 else 2
        h,_,_=endpoints(modes0,f,1-F(tau,f),N,True)
        assert D*h<1
        row=(a,b,f,tau,D)
        cap=F('.055' if b==13 else '.06')
        _,y,z=[root(F(1,d)) for d,_ in modes0]
        assert min(mass(f)-y-root(3)*z,mass(f)-2*y)/3-h>cap
        assert all(linear(*row,2,'.75',shift=j)>cap for j in (2,4))
        W=(('2.358','.626',1) if b==7 else ('3.5','1.75',1) if b==9 else (2,'1.25',1))
        C=2*root(max(f,19))
        def gap(gamma,threshold):
            assert root(gamma/D)+C*root(root(1/(gamma*D)))<threshold
            assert gamma+C*root(1/(gamma*D))<threshold
        if f==16:
            assert linear(a,b,f,0,D,*W)>F('.152')
        if f==121 or b==9:
            threshold=F('.1675')
            assert linear(*row,*W)>threshold
            gap(F(1,6),threshold)
            continue
        if f==16:
            gap(F('.15'),F('.152'))
            # h' = sqrt(.15(D-1)). Lower bound from the rational row.
            assert (6+F(2,3)+F(1,15))*F('.15')-F(4,5)*root(F('.15')/(D-1))>1
        gamma=F('.1395' if b==7 else '.126')
        threshold=F('.1401' if b==7 else '.128')
        assert linear(*row,*W)>threshold
        gap(gamma,threshold)
        if b==7:
            assert linear(*row,'18.25','7.25',8,('1.25',1,1,'.4',1))>F('2.028')
        else:
            assert linear(*row,16,11,8,(2,1,1,1,1))>F('2.37' if f==13 else '2.22')
        eta,Q=root(F(1,D)),1-F(tau,f)
        V=(Q*Q+F(1,a)+F(2,b)+F(2,lcm(a,b)))/(6*cap)
        upper,lower={(7,16):('3.64','3.85'),(13,13):('3.75','3.89'),
                     (13,16):('3.49','3.72')}[b,f]
        assert V < F(upper) < F(lower) < 7-F(tau*tau,f)-(root(6)-2*gamma/root(gamma)+eta)**2
        eps=F('.0004' if b==7 else '.0015')
        assert C*root(1/(gamma*D))<eps
        for w in (gamma,F(1,6) if f==13 else F('.15')):
            x=w*(1-5*w)
            c=6-F(tau*tau,f)-12*w-10*x/root(x)+6*eta**2+5*eta+8*eps
            assert c < F('2.026' if b==7 else ('2.27' if f==13 else '2.10'))
    print('Positive third-moment and energy inequalities passed')

if __name__=='__main__':
    tails()
    descent_five()
    pure,non = sieve()
    assert pure=={(5,7,16),(5,7,121),(5,7,256),(5,9,16),
                  (13,13,13),(13,13,16),(28,7,7)}
    assert {(a,b,f,g) for a,b,f,g in non if a!=5}=={
        (8,7,49,49),(28,7,7,7),(56,7,7,7),(77,7,7,7)}
    assert all(a!=5 or (b in (7,9) and f==g>=16) for a,b,f,g in non)
    ratios()
    low_periods()
    high_periods()
    thirteen()
    positive()
