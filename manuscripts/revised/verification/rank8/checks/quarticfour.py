"""A rational supplementary four in degree four. Scalar and residue tests."""
from functools import cache
from fractions import Fraction as F
from itertools import product, combinations
from math import prod, isqrt, gcd
from collections import Counter, defaultdict
from quarticthird import high, H2, indicators, joint, R, root
from octthird import rootinv

EPS = F(1,10**7)
CUT = 10000
TWO = [(1,0),(0,1),(1,1),(2,1),(3,1),(4,1),(5,1),(6,1),(8,1)]
THREE = [(20,20),(25,20),(28,20),(30,20),(36,18),(36,20),(40,20),
         (40,25),(45,18),(50,15),(50,18),(55,16),(60,15),(60,20),
         (60,30),(60,40),(80,15),(80,20),(80,40),(100,30),(100,40),
         (120,25),(120,40),(160,40),(200,40)]


def ds(ph):
    return tuple(q[0] for q in ph)


def cyclic(ph):
    a,b,c=ds(ph)
    return a if b==c else 1


@cache
def windows(ph):
    A=[(F(l),F(m),EPS+sum(root(H2(i,l,m)) for i in ph)) for l,m in TWO]
    B=[(F(l,20),F(m,20),EPS+F(sum(joint(*i,l,m,20) for i in ph),20*R))
       for l,m in THREE]
    return A,B


@cache
def bound(ph,t):
    A,B=windows(ph)
    # Intersection of the two lower bounds on R
    b=F(4,5)/t-F(3,5)
    return min((v+F(9,10)-(m+F(1,2))*b)/(l+1+F(8,5)*(m+F(1,2)))
               for l,m,v in B)


@cache
def prices(ph,s,q,r,cap=F(2,5)):
    A,B=windows(ph)
    return (all(l*s+m*q<=v for l,m,v in A)
            and all(l*s+m*q+r<=v+cap for l,m,v in B))


@cache
def factors(n):
    p=2
    out={}
    while p*p<=n:
        while n%p==0:
            out[p]=out.get(p,0)+1
            n//=p
        p+=1 if p==2 else 2
    if n>1:out[n]=1
    return out


def ordp(n,p=2):
    return factors(n).get(p,0)


def oddpart(n):
    return prod(p for p,k in factors(n).items() if p!=2 and k%2)


@cache
def mass(n):
    return F(3,4)-sum(F(1,r) for r in n)


@cache
def arithmetic(a,b,c,n):
    s=mass(n)
    delta=a*b*c
    k=a if b==c else 1
    P=prod(n)
    if k%oddpart(P):return False
    if ordp(P*delta)%2:
        if any(d%2 for d in (a,b,c)):return False
        if b!=c and max(map(ordp,n))>=3:return False
    if sum(r%4==2 for r in n) not in (0,2):return False
    for p in factors(P):
        if p==2:continue
        u=ordp(P,p)+ordp(delta,p)
        if u%2 or pow(P*delta//p**u,(p-1)//2,p)!=1:return False
        M=max(ordp(r,p) for r in n)
        if ordp(s.denominator,p)!=M:return False
        B=[r for r in n if ordp(r,p)==1]
        if not B:continue
        if M>=2:
            if len(B)!=2 or sum(B)%(p*p) or sum(B)<2*p*p:return False
        elif len(B)==1:
            if k%p:return False
        elif len(B)==2:
            if delta%p or (B[0]-B[1])%(p*p):return False
            if not any(pow(d,(p-1)//2,p)==1 for d in
                       ((a,b,c) if b!=c else (a,))):return False
        else:
            if k%p or not any((sum(B)-r)%(p*p)==0 and sum(B)-r>=2*p*p
                              for r in B):return False
    return True


def arithmetic_at(ph,n):
    return arithmetic(*ds(ph),n)


def split(ph):
    a,b,c=ds(ph)
    return any(d%8==1 for d in ((a,b,c) if b!=c else (a,)))


@cache
def single9(ph):
    # Upper bound on 2s+Q from the unramified modes at three.
    a,b,c=ds(ph)
    S=[root(H2(i,2,1)) for i in ph]
    if a*b*c%3:
        zero=S[0] if b==c else min(S)
        return EPS+F(5,6)*sum(S)-zero/3
    if b!=c:
        return EPS+sum(v/2 if d%3 else v for d,v in zip(ds(ph),S))
    return EPS+sum(S)


@cache
def two9(ph):
    # Upper bound on 3s+Q+R_h with h=+3 or -3, unramified at three.
    assert prod(ds(ph))%3
    return EPS+F(2,5)+F(sum(max(2*rootinv(c[0]),joint(*c,3,1,1))
                              for c in ph),R)


def moment(n,w,t):
    s=mass(n)
    q=1-sum(F(i,r) for i,r in zip(w,n))
    L=s*s+F(1,4)+4*sum(F(1,r*r) for r in n)
    if s<F(1,4) or q>1 or 2*L>1+s:return
    if q<max(1-2*s,2*s-1+F(1,t),3*L-1-s,4*s-3+2*(1-s)**2/(1-L)):
        return
    if q*q+4*sum(F(i,r)**2 for i,r in zip(w,n))>1:return
    if q*q/s+sum(F(i*i,r) for i,r in zip(w,n))>8:return
    r=max(5*s-2*q-2+F(2,t),s+(q-1)/2,4*L-1-s-q,12*L-5*s-3*q-3)
    if all(a%3 or a==9 for a in n):
        r=max(r,s-F(n.count(9),18)) if n.count(9)<3 else r
    return s,q,r


def same(n,w,I):
    return all((n[i]+n[j]-2*(w[i]-w[j]))%8==0 for i,j in combinations(I,2))


def blocks(ph,ns,ws,t):
    n=(4,)+ns
    w=(0,)+ws
    # If a multiple of eight occurs and t>=3/2, the four
    # meets all the dimension labels. The same holds for t=2.
    allP=(t==2 or (t>1 and any(a%8==0 for a in ns)) or not split(ph))
    J=[i for i in (1,2,3) if n[i]%4==0]
    for T in product((0,1),repeat=len(J)):
        I=(0,)+tuple(i for i,a in zip(J,T) if a)
        if not same(n,w,I):continue
        O=tuple(i for i in J if i not in I)
        if allP and O:
            if len(O)<2 or not same(n,w,O):continue
            if sum(F(1,n[i]) for i in O).denominator%2==0:continue
            if sum(F(1-w[i],n[i]) for i in O):continue
        if t==F(3,2) and any(n[i]%8==0 for i in I):continue
        yield I,O


def parity(n,w):
    I=[i for i,t in enumerate(n) if t%4==2]
    if I and sum(F(1-w[i],n[i]) for i in I):return False
    for p in factors(prod(n)):
        if p==2 or max(ordp(r,p) for r in n)<2:continue
        J=[i for i,t in enumerate(n) if ordp(t,p)==1]
        if J and (w[J[0]]-w[J[1]])%p:return False
    return True


@cache
def elig(s,t):
    return [ph for ph in high() if s<=bound(ph,t)]


def fixed(n):
    j=n.count(9) if all(a%3 or a==9 for a in n) else 0
    phs=[ph for ph in elig(mass(n),2) if arithmetic_at(ph,n)]
    if not phs:return
    for w in product(*(indicators(k,1) for k in n)):
        if not parity(n,w):continue
        for t in (1,F(3,2),2):
            M=moment(n,w,t)
            if M is None:continue
            for ph in phs:
                if mass(n)>bound(ph,t) or not prices(ph,*M):continue
                s,q,r=M
                if j==1 and 2*s+q>single9(ph):continue
                if j==2 and prod(ds(ph))%3 and 4*s+q+F(2,9)>two9(ph):continue
                assert not all(d%2 and z==0 for d,z,_ in ph)
                for I,O in blocks(ph,n,w,t):
                    yield ph,n,w,t,I,O


def triples():
    # The two pairs with an eight have separate arguments.
    a={cyclic(ph) for ph in high()}
    sq={i for d in a for i in range(1,d+1,2) if d%i==0}
    for f in range(6,15):
        for g in range(f,54):
            if 7 in (f,g) or (f,g) in ((8,8),(8,9)):continue
            x=F(2059,10000)-F(1,f)-F(1,g)
            if x>=F(1,g):continue
            r=min(CUT-1,int(1/x)) if x>0 else CUT-1
            for j in sorted(sq):
                for b in (1,2):
                    m=b*oddpart(f*g*j)
                    for k in range(1,isqrt(r//m)+1):
                        h=m*k*k
                        if h>=g and h!=7:yield f,g,h


def small():
    out=[]
    for n in triples():
        out.extend(fixed(n))
    return out


def tail():
    out=[]
    for f in range(6,15):
        for g in range(f,54):
            if 7 in (f,g) or (f,g) in ((8,8),(8,9)):continue
            S=F(3,4)-F(1,f)-F(1,g)
            s=S-F(1,CUT)
            if s>=F(5441,10000):continue
            if (f%4==2)!=(g%4==2):continue
            L=s*s+F(1,4)+F(4,f*f)+F(4,g*g)
            for i,j in product(indicators(f,1),indicators(g,1)):
                if f%4==2 and g*(i-1)+f*(j-1):continue
                v=1-F(i,f)-F(j,g)
                E=8-F(i*i,f)-F(j*j,g)
                if E<0:continue
                e=root(E/CUT)
                q=max(v-e,1-2*S,2*s-F(1,2),3*L-1-S,4*s-3+2*(1-S)**2/(1-L))
                Q=min(v+e,F(1))
                if q>Q or q*q+F(4*i*i,f*f)+F(4*j*j,g*g)>1:continue
                for ph in elig(s,2):
                    A,B=windows(ph)
                    if any(l*s+m*q>v0 for l,m,v0 in A):continue
                    forms=((5,-2,-1),(1,F(1,2),-F(1,2)),
                           (-1,-1,4*L-1),(-5,-3,12*L-3))
                    if any(min((l+a)*s,(l+a)*S)+min((m+b)*q,(m+b)*Q)+c
                           >v0+F(2,5) for l,m,v0 in B for a,b,c in forms):
                        continue
                    out.append((f,g,i,j,ds(ph)))
    return out


def bounds89():
    # Single nine
    def choices(h):
        s=F(37,72)-F(1,h)
        for ph in high():
            q=2*s-F(7,18)
            if prices(ph,s,q,s-F(1,18)) and 2*s+q<=single9(ph):
                yield ph
    assert [ds(ph) for ph in choices(64)]==[(5,15,15)]
    short={(h,ds(ph)) for h in range(9,64) if h%3 for ph in choices(h)
           if arithmetic_at(ph,(8,9,h))}
    # Two poles of valuation two
    a=F(1491,1000)
    for ph in high():
        if cyclic(ph)%3!=2 or ds(ph)[1]%3==0:continue
        c,d,e=(root(H2(i,2,1)) for i in ph)
        assert 2*c/3+d+e+EPS<a
    # A pole of larger order. Project also on B when j is nonzero.
    s=F(37,72)-F(1,648)
    rows=[]
    for j,r,k in product((-1,1),range(-8,9),range(-2,3)):
        if (r-j)%2 or (k-j)%2:continue
        if 4+4*j*j+r*r+(4-2*j-r)**2>16+4*r+4*k:continue
        den=1+F(k-r,4)-F(1,8)
        if den<=0:continue
        rows.append((j,r,k))
        q=2*s-F(23,54)+F(1,16)/den
        u=s+(q-1)/2+F(1,8-2*k)
        assert not any(prices(ph,s,q,u) for ph in high())
    assert rows==[(-1,3,1),(1,1,-1),(1,1,1),(1,3,1)]
    K=(8,16,16)
    # When j=v=0. The last h is the endpoint for the entire tail.
    for h in (81,324,405,486,567,648):
        s=F(37,72)-F(1,h)
        q=2*s-F(23,54)
        if h==81:q=F(23,36)-F(1,h)
        u=s+(q-1)/2+F(1,8)
        fields={ds(ph) for ph in high() if prices(ph,s,q,u)
                and (h==648 or arithmetic_at(ph,(8,9,h)))}
        assert fields==({K} if h in (81,324) else set() if h<648 else
                        {K,(5,15,15),(5,8,40),(8,12,24)})
    # Real part different from 3/2. At the infinite endpoint only
    # the field of conductor 16 can need the extra test below.
    for h in (81,324,648,729,1296):
        s=F(37,72)-F(1,h)
        q=2*s-F(23,54)
        if h in (81,729):q=F(23,36)-F(1,h)
        if h==324:
            w=[i for i in indicators(h,1) if i%4==0 and i%3==1
               and F(23,36)-F(i,h)>=q]
            assert max(w)==4
            q=F(23,36)-F(4,h)
        u=s+(q-1)/2+F(17,72)
        if h==648:
            assert not any(prices(ph,s,q,u) for ph in high()
                           if ds(ph) in ((5,8,40),(8,12,24)))
        else:
            cap=F(2,5) if h!=81 else F(3936,10000)
            assert not any(prices(ph,s,q,u,cap) for ph in high() if ds(ph)==K)
    # Two positive forms on the trivial upper triangular type.
    for a,b in [(1,1),(-F(1,2),1),(0,-1),(0,0)]:
        for c,d,e in [(1,1,0),(-F(1,3),1,0),(0,-F(1,2),F(1,2)),
                      (0,-F(1,2),-F(1,2)),(0,0,0)]:
            for z in (-F(1,5),1):
                A,B,C,Y=a*c*z,b*c*z,a*d*z,a*e*z
                assert F(7,6)-2*A+B+C>=0
                assert 2+3*A+B+C-3*Y>=0
            assert (F(3,16)*(3*c+d+2*e))**2<=(1+3*c)*(F(7,6)-c+d)/8
            assert (F(1,10)*(-1+30*c+11*d+13*e))**2<=F(4,7)*(1+3*c)*(2+4*c+d-3*e)
    from octthird import rootinv
    for ph in high():
        if ds(ph)==(8,12,24):
            assert EPS+F(2,5)+F(sum(joint(*i,3,1,1) for i in ph),R)<F(2586,1000)
        if ds(ph) in (K,(5,8,40)):
            total=sum(max(joint(*i,3,1,1),2*rootinv(i[0])) for i in ph)
            assert EPS+F(2,5)+F(total,R)<F(2689,1000)
    return sorted(short)


@cache
def tails(m,n,t):
    if n<0 or (n-t)%2 or t*t>m*n:return ()
    if not m:return ((),) if n==t==0 else ()
    return tuple((x,)+v for x in range(-isqrt(n),isqrt(n)+1)
                 for v in tails(m-1,n-x*x,t-x))


def dot(v,w):
    return sum(x*y for x,y in zip(v,w))


def frame81():
    A=(-1,-1,0,0,0,0,1)
    def next_row(B,n,t,products):
        for v in tails(7,n,t):
            if n==7 and any((x-y)%2 for x,y in zip(v,A)):continue
            if any(v[j]<v[j-1] and all(u[j]==u[j-1] for u in B)
                   for j in range(1,7)):continue
            if all(dot(u,v)==x for u,x in zip(B,products)):yield v
    cnt=Counter()
    masks=[tuple((1+(i==j))*e for i,e in enumerate((1,)+v))
           for j in range(7) for v in product((-1,1),repeat=6)]
    for B in next_row((A,),7,1,(-1,)):
        cnt[1]+=1
        for C in next_row((A,B),8,0,(-1,-1)):
            cnt[2]+=1
            D=[w for w in masks if all(dot(w,z)==0 for z in (A,B,C))]
            cnt[3]+=len(D)
            for v in next_row((A,B,C),10,0,(0,0,-3)):
                assert all(dot(v,w) for w in D)
    return cnt[1],cnt[2],cnt[3]


def two_eights():
    # Small h when t<=1 in the two separated families.
    for g in (8,9):
        for h in range(g,18):
            if any(t<=1 for _,n,w,t,I,O in fixed((8,g,h))):
                raise AssertionError((8,g,h))


def unit16():
    # Basis 1, sqrt(2), x, z with x^2=2+sqrt(2), z^2=2-sqrt(2).
    def mul(X,Y):
        a,b,c,d=X
        f,g,h,i=Y
        return (a*f+2*(b*g+c*h+d*i),a*g+f*b+c*h-d*i+c*i+d*h,
                a*h+f*c+b*(h+i)+g*(c+d),a*i+f*d+b*(h-i)+g*(c-d))
    def rot(v):
        a,b,c,d=v
        return a,-b,-d,c
    def multiply(L):
        z=(1,0,0,0)
        for w in L:z=mul(z,w)
        return z
    ans=[]
    p=(2,0,-1,0)
    N=multiply((p,rot(p),rot(rot(p)),rot(rot(rot(p)))))
    assert N==(2,0,0,0)
    for j in range(4):
        cases=set()
        for b,c,d in product(range(2),repeat=3):
            u=(1,b,c,d)
            z=multiply([p]*j+[u,u])
            g=rot(z)
            q=rot(g)
            h=rot(q)
            a=multiply((g,q,h))
            m=mul(a,z)[0]
            assert m%2**(j+1)==2**j
            cases.add(tuple((mul(v,a)[0]//2**j)*pow(m//2**j,-1,4)%4
                            for v in (g,q,h)))
        assert len(cases)==1
        ans.append(cases.pop())
    return ans


def positive(A):
    # Symmetric elimination, with integer entries.
    while A:
        a,*u=A[0]
        if a<0 or (not a and any(u)):return False
        M=[row[1:] for row in A[1:]]
        if not a:A=M
        else:A=[[a*v-r*t for v,t in zip(row,u)] for row,r in zip(M,u)]
    return True


def gram(n,M,N,w):
    # M_ij = n_i S_ij, N_ij = n_i V_ij.
    v=0
    m=1
    rows=M+N
    c=(1,)*4+w
    for i,B in enumerate(rows):
        for j,C in enumerate(rows[:i+1]):
            D=n[i%4]*n[j%4]
            k=c[i]*c[j]
            u=-sum(f*x*y for f,x,y in zip(n,B,C))-k*v
            a=gcd(D,k*m)
            if u%a:return False
            b=D//a
            v+=m*(u//a*pow(k*m//a,-1,b)%b)
            m*=b
    return True


def matrices(n,w,G,B,P=None):
    # B is the A-row, scaled by four. P is the scaled S-matrix for V.
    pairs=((1,2),(1,3),(2,3))
    V=P is not None
    M=[[0]*4 for _ in n]
    M[0]=list(B)
    for i in range(1,4):
        if (B[i]*n[i])%4:return
        M[i][0]=B[i]*n[i]//4

    def grid(i,j):
        d=gcd(n[i],n[j])
        if V and d%2:return [(P[i][j],P[j][i])]
        b=d//2 if V else d
        r=b if V and not (w[i] or w[j]) else b-1
        return [(k*(n[i]//b),k*(n[j]//b)) for k in range(-r,r+1)]
    for z in product(*(grid(i,j) for i,j in pairs)):
        for (i,j),(x,y) in zip(pairs,z):M[i][j]=x;M[j][i]=y
        for i in range(1,4):
            M[i][i]=0
            M[i][i]=n[i]-4*(w[i] if V else 1)-sum(M[i])
        if any(4*(w[i]**2 if V else 1)+sum(x*x for x in row)>n[i]**2
               for i,row in enumerate(M)):continue
        if V and any((M[i][i]%2 if n[i]%2==0 else M[i][i]!=P[i][i])
                     for i in range(4)):continue
        if not V and any((x-y)%2 for g in G for i,j in combinations(g,2)
                         for x,y in zip(M[i],M[j])):continue
        yield [r[:] for r in M]


def square(e):
    ph,ns,v,t,I,O=e
    n=(4,)+ns
    w=(0,)+v
    J=tuple(i for i,a in enumerate(n) if a%4==2)
    G=(I,J)
    assert t>1
    H=prod(n)
    def signs(M,N,k):
        return positive([[((i==j)*n[i]+N[i][j]+k*M[i][j])*(H//n[i])
                          for j in range(4)] for i in range(4)])
    for B in product(range(-2,3),repeat=4):
        a=B[0]
        if a<0 or sum(B) or sum(x*x for x in B)>4+2*a:continue
        if any(B[i] and n[i]%2 for i in range(4)):continue
        if sum(B[i] for i in J):continue
        if a%2 and any(k%8==0 for k in n):continue
        if (not a or not O or not split(ph)) and sum(B[i] for i in I):continue
        for Y in product((-2,0,2,4),repeat=4):
            if 4+Y[0]-2*a!=4*t or sum(Y)!=4 or sum(x*x for x in Y)>16:continue
            if any(x and f%4 for x,f in zip(Y,n)) or sum(Y[i] for i in I)!=4:continue
            for M in matrices(n,w,G,B):
                for N in matrices(n,w,G,Y,M):
                    if any((n[i]*r+n[j]*s-2*x+2*y)%8
                           for g in G for i,j in combinations(g,2)
                           for r,s,x,y in zip(M[i],M[j],N[i],N[j])):continue
                    if not signs(M,N,-2) or not signs(M,N,2):continue
                    yield gram(n,M,N,w)


def run():
    assert len(high())==209
    assert max(bound(ph,1) for ph in high())<F(443,1000)
    assert max(bound(ph,2) for ph in high() if all(d%2 and z==0 for d,z,_ in ph))<F(435,1000)
    assert max(bound(ph,2) for ph in high())<F(5441,10000)
    T=tail()
    print("Four in degree four, tail",len(T),sorted(set(z[:2] for z in T)))
    for f,g,i,j,d in T:
        if (f,g)==(6,6):assert prod(d)%3
        elif (f,g)==(8,11):assert prod(d)%11
        else:assert (f,g,i,j,d)==(8,12,0,4,(5,15,15))
    A=small()
    assert all(t>1 for _,_,_,t,_,_ in A)
    print("  finite profiles",len(A),len({e[1] for e in A}))
    L=[e for e in A if e[1]==(9,9,16)]
    assert [(ds(p),w) for p,n,w,t,I,O in L]==[((8,12,24),(1,1,2))]
    U=[z for e in A if e[1][:2]!=(8,16) and e not in L for z in square(e)]
    print("  matrices before and after trace congruence",len(U),sum(U))
    assert not any(U)
    K=(8,16,16)
    B=[(n[-1],w,ds(ph)) for ph,n,w,t,I,O in A if n[:2]==(8,16)]
    assert sorted(B)==[(16,(2,2,2),K),(25,(2,2,1),K),(32,(2,2,2),K),(36,(2,2,0),K)]
    print("  eight and sixteen",sorted(B))
    two_eights()
    short=bounds89()
    assert short==[(40,(5,15,15))]
    print("  single nine",short)
    assert [ds(ph) for ph in high() if arithmetic_at(ph,(8,9,9))
            and prices(ph,F(29,72),F(19,36),F(7,24))]==[K]
    s=F(325,648)
    q=s+F(1,8)
    assert [ds(ph) for ph in high() if arithmetic_at(ph,(8,9,81))
            and prices(ph,s,q,s+F(17,72)+(q-1)/2)]==[K]
    print("  rows and sign patterns at 81",frame81())
    print("  traces divided by four at conductor 16",unit16())


if __name__=='__main__':run()
