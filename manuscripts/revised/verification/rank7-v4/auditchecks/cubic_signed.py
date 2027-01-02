"""Cubic signed descent. Enumerate ratios in the full trace lattice,
independently of the primitive unit generator. Use an integral quadratic
discriminant in b to test pairing, and solve for f from the joint gcd.
"""
from cubic_shapes import Model,determinant,divisors,gcd,isqrt,Q,sq,factors
from itertools import product
from functools import cache
def ratios(K,h):
    # v = i + j*r + k*sigma(r), with 3i+m(j+k) equal to trace t.
    m=K.weights[1]
    q=isqrt(4*h*h//(3*K.c))
    for j,k in product(range(-q,q+1),repeat=2):
        if j==k==0:continue
        u=K.add(K.scale(K.x,j),K.scale(K.y,k))
        s=K.tr(u)
        assert s==m*(j+k)
        if min(u,K.sig(u),K.sig(K.sig(u)))!=u:continue
        p=K.var(u)
        if p>=h*h:continue
        a=(s*s-p)//3;b=K.det(u)
        for i in range((isqrt(p)-s)//3+1,(h-s)//3+1):
            t=3*i+s
            n=i**3+s*i*i+a*i+b
            if n<=0 or t**3%n:continue
            z=K.add(u,K.const(i))
            B=(t*t-p)//3
            if B**3%(n*n):continue
            R=abs(determinant([K.one,z,K.mul(z,z)]))*K.c
            assert R and K.det(z)==n and t>0 and B>0
            yield z,R

def small(K,pool):
    c=K.c
    rational=[]
    singles=0
    for W,A,B,C,M,G in K.companions():
        for E in range(c,113,c):
            if E%M or gcd(*G)%M:continue
            s=E-3-E//M*A
            if s>0 and E%s==0 and E//s>=3 and sq(E**3*(E//s)*(M**3//C)):
                rational.append((E,W,M,E//s))
        if M%2==0:continue
        t=Q(3,4)-Q(A,M)
        r=Q(1,c)-Q(K.var(W),M**2)
        if min(t,r)<=0:continue
        u=K.sig(W)
        inv=K.mul(u,K.sig(u))
        if all(K.tr(K.mul(v,v,inv))>=7*M*C for v in (u,K.sig(u))):continue
        singles+=1
        x=Q(1,28) if c==7 else Q(1,8)
        assert t>=Q(1,4) and r<=(t-x)**2
    assert rational=={7:[(35,(0,0,1),7,5)],9:[(36,(0,0,1),9,4)],13:[]}[c]
    assert singles=={7:2329,9:1469,13:497}[c]
    numbers=[z for z,r in pool if K.tr(z)<=(64 if c==7 else 16)
             and all(x%2==y for x,y in zip(z,K.one))]
    assert len(numbers)==(5 if c==7 else 0)
    assert all(K.tr(z)>=19 and K.det(K.add(K.scale(z,2),K.const(-3)))<0 for z in numbers)
    print('Rational E, singleton four and ratio count',c,rational,singles,len(numbers))

def large(K,pool):
    c=K.c
    # Compare the lattice-orbit search to the independent unit parametrization.
    h=190 if c==7 else 19
    def canonical(v):return min(v,K.sig(v),K.sig(K.sig(v)))
    assert {z for z,r in pool}=={canonical(K.scale(W,j)) for W,A,B,C,d,G in K.shapes(h.bit_length())
                               for j in range(1,h//A+1)}
    r=max(x for a,x in pool)
    bits=(r*r*(1+r**3)).bit_length()
    def prim():
        for W,A,B,C,d,G in K.shapes(bits):
            P=A*A-3*B
            # 36*c*(Pz+b^2*Pw)<=49*(Az+b*Aw)^2 is equivalent to
            # rz-98*Az*Aw*b+rw*b^2<=0, where rz=36*c*Pz-49*Az^2.
            # rw>0 except for the exceptional primitive at seven.
            yield W,A,P,C,d,G,36*c*P-49*A*A
    els=sorted(prim(),key=lambda t:t[-1])
    small=[v for v in els if v[-1]<=0]
    others=[v for v in els if v[-1]>0]
    ds={d for a,q in pool for d in divisors(q)}
    count=0
    finals={}
    # If ry>0, a nonnegative discriminant is necessary. Split the
    # high-variance slice directly at the minimum positive ry/Ay^2.
    low=min(Q(v[-1],v[1]**2) for v in others)
    print('Signed',c,len(pool),'ratios, cutoff',bits,'bits,',len(els),'primitive elements,',len(small),'nonpositive')
    for Z,A,P,C,d,G,u in els:
        choices=small if u*low>49*49*A*A else els
        if not choices:continue
        gg=gcd(*G)
        bs=[b for b in ds if gg%b==0]
        for W,R,H,T,e,J,y in choices:
            if u>0 and y>0 and u*y>(49*A*R)**2:continue
            for b in bs:
                if u-98*A*R*b+y*b*b>0:continue
                X=A+b*R
                if X>=1<<bits:continue
                g=gcd(*(z+b*w for z,w in zip(G,J)))
                if g<=X:continue
                count+=1
                m,a=divmod(b**3*T,C)
                if a:continue
                # f=L/(L-X)=1+X/(L-X). Hence n=L-X divides both X and the gcd.
                for n in divisors(gcd(X,g)):
                    if n%d:continue
                    F=1+X//n
                    if F<7:continue
                    L=F*n
                    if g%L or L%(e*b) or c*(P+b*b*H)>L*L:continue
                    M=L//b
                    N=L**3//C
                    O=M**3//T
                    if N%(c*c) or N<5*c*c or O%(c*c) or O<4*c*c or not sq(F*N*O):continue
                    for alpha,rr in pool:
                        if rr**3%m or rr**2%F or rr**2*(m+1)%L:continue
                        fin=finals.setdefault((Z,L,W,M,F),set())
                        translates=(alpha,K.sig(alpha),K.sig(K.sig(alpha)))
                        vals=[K.tr(K.mul(a,Z)) for a in translates]
                        for a,t in zip(translates,vals):
                            if t>min(vals) and c*K.var(K.mul(a,Z))<=L**2 and (X-t)**3>=27*b**3*T:
                                fin.add(a)
    stats=(len(pool),r,bits,len(els),count,len(finals))
    print('Signed',c,stats,finals)
    assert stats=={7:(282,624169,97,9485,55,4),9:(14,477,45,1257,7,0)}[c]
    hit={k:v for k,v in finals.items() if v}
    assert hit==({((1,3,2),28,(0,1,3),28,7):{(0,-1,1)}} if c==7 else {})
    if hit:
        z,a=(1,3,2),(0,-1,1)
        roots=[(K.l,K.r),(-1-1/K.l,-1-1/K.r),(-1/(K.l+1),-1/(K.r+1))]
        def it(x,j):
            u,v=roots[j]
            values=[(b*u**k,b*v**k) for k,b in enumerate(x)]
            return sum(min(t) for t in values),sum(max(t) for t in values)
        assert it(z,2)[1]<min(it(z,j)[0] for j in (0,1))
        assert it(a,0)[1]<min(it(a,j)[0] for j in (1,2))
        print('Sole survivor ruled out by disjoint minima',[(it(z,j),it(a,j)) for j in range(3)])
def main():
    triples=[]
    for A in range(4,10):
        for B in range(1,(A*A+2)//3):
            for C in range(1,(A**3+26)//27):
                if A**2%C==B%C==0 and 0<A*(4*B-A*A)<=9*C and all(e<=2 for p,e in factors(C)):
                    triples.append((A,B,C))
    assert triples==[(7,14,7),(9,21,3)]
    for c in 7,9,13:
        K=Model(c)
        pool=list(ratios(K,{7:190,9:19,13:16}[c]))
        small(K,pool)
        if c!=13:large(K,pool)
if __name__=='__main__':main()
