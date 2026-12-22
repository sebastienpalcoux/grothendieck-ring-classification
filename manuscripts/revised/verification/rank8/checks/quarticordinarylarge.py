"""Tangent cuts for the two large signed orbits."""
from math import isqrt, gcd
from itertools import combinations_with_replacement
from quartic_field import ONE, Field, fourier_num, minus, rays, scale
from fractions import Fraction
from pathlib import Path
import json

FIELDS=[(5,8,40),(8,5,40),(5,12,60),(5,13,65),(5,20,20),(5,15,15)]
GRID=10**9
D=GRID**3
Z=range(18)
def add(*vs):
    return tuple(map(sum,zip(*vs)))
def mul(a,v):
    return tuple(a*x for x in v)
def sub(v,w):
    return add(v,mul(-1,w))
ev=[tuple(int(i==j) for i in Z) for j in Z]
zero=(0,)*18
one=ev[-1]
q=(zero,zero,ev[0],ev[1])
y=(zero,zero,ev[2],ev[3])
r=(zero,*ev[4:7])
z=(zero,*ev[7:10])
p=(zero,*ev[10:13])
o=ev[13:17]
s,t,Q=map(lambda v:add(*v),(p,q,y))
def mode(ds,v,j):
    if ds[1]==ds[2] and j>1:return [sub(v[0],v[1]),sub(v[2],v[3])]
    return [sub(mul(2,add(v[0],v[j])),add(*v))]
def le(v,k=0,u=1):
    return sub(mul(D*u,v),mul(D*k,one))
def ge(v,k=0,u=1):
    return mul(-1,le(v,k,u))

class Poly:
    def __init__(self,ds,trans=False,blocks=()):
        assert not (trans and blocks)
        self.ds=ds;self.rows=[];self.cones=[]
        def row(v):
            self.rows.append(le(v))
        def eq(v):
            row(v);row(mul(-1,v))
        def form(terms,c):
            self.cones.append((terms,c))
        for v in p[1:]:row(mul(-1,v))
        for v in q[2:]+r[1:]:self.rows.append(ge(v,1,200))
        row(sub(Q,one));row(sub(s,one))
        row(sub(sub(mul(2,t),one),Q))
        row(sub(sub(one,mul(2,t)),Q))
        eq(sub(add(t,*r),one));eq(sub(add(Q,*z),one))
        costs=[(GRID,s,one)]
        if trans:
            for v in o:row(mul(-1,v))
            eq(sub(add(s,*o),one))
        if blocks:
            assert len(blocks)<=4 and sum(a[2] for a in blocks)==4
            for i,(_,_,k) in enumerate(blocks):
                row(mul(-1,o[i]))
                costs.append((4*GRID//k,o[i],one))
            eq(sub(add(s,*o[:len(blocks)]),one))
        else:costs.append((GRID,sub(one,s),one))
        form([(2*a,v,w) for a,v,w in costs],mul(GRID,add(one,t)))
        form([(3*a,v,w) for a,v,w in costs],mul(GRID,add(one,t,Q)))
        form(costs+[(2*GRID,sub(one,t),add(Q,mul(3,one),mul(-4,t)))],mul(GRID,one))
        form([(GRID,v,w) for v,w in zip(y[2:]+z[1:],q[2:]+r[1:])],mul(8*GRID,one))

        for j,g in enumerate(ds,1):
            faithful=ds[1]==ds[2] and j>1
            if j==3 and faithful:continue
            A,Y,R,W,P,O=[mode(ds,v,j) for v in (q,y,r,z,p,o)]
            U=A+R;V=Y+W
            AX=[(GRID,u,one) for u in U]
            BX=[(GRID,v,one) for v in V]
            CX=[(GRID,w,one) for w in P]
            if trans:CX.extend((GRID,h,one) for h in O)
            if blocks:
                for i,(b,a,k) in enumerate(blocks):
                    if g==b:
                        assert a>=0 and k%2==0
                        CX.append((4*a//k,o[i],one))
            def comb(sig):
                return [(GRID,add(u,mul(sig,v)),one) for u,v in zip(U,V)]
            def scaled(t,V=CX):
                return [(t*u,v,w) for u,v,w in V]
            # Slack 10^-6 on squared norms, 0.00001 on divided absolute-value tests.
            def test(bound,X):
                form(X,mul(bound*GRID//g+GRID//10**6+1,one))
            def extra(X,sign):
                # 2 ||C||^2 <= 2/g - sign/sqrt(g) plus slack.
                a=isqrt(GRID*GRID//g)
                form([(2*t,u,v) for t,u,v in X],sub(mul(2*GRID//g+GRID//10**5,one),mul(a,sign)))
            test(gcd(g,4),AX)
            test(gcd(g,4),BX)
            test(gcd(g,2),CX)
            test(4,AX+scaled(2))
            if g%2==0:
                for sig in [-1,1]:
                    test(4,comb(sig)+scaled(2))
                    for sig2 in [-1,1]:
                        a=isqrt(GRID*GRID//g)
                        form(CX,sub(mul(2*GRID//g+GRID//10**5,one),
                                    mul(a,add(mul(sig,A[-1]),mul(sig2,Y[-1])))))
            elif faithful:
                for sig in [-1,1]:
                    test(2,comb(sig))
                    test(4,comb(sig)+scaled(2))
                for i,h,l in [(1,0,1),(0,1,1),(3,4,5),(4,3,5),(5,12,13),(12,5,13)]:
                    a=isqrt(GRID*GRID//g)
                    for sig in [-1,1]:
                        for sig2 in [-1,1]:
                            form(scaled(2*l),sub(mul(l*(2*GRID//g+GRID//10**5),one),
                                        mul(a,add(mul(sig*i,A[-1]),mul(sig2*h,Y[-1])))))
            else:
                sig=1 if g%8==5 else -1
                test(4,comb(sig)+scaled(4))
                test(4,comb(-sig))
                for v in [-1,1]:extra(CX,mul(v,add(A[0],mul(sig,Y[0]))))

    def cut(self,j,V):
        if j<0:
            assert 0<-j<=len(self.rows) and not V
            return self.rows[-j-1]
        assert j<len(self.cones)
        terms,C=self.cones[j]
        assert len(V)==len(terms)
        return add(mul(-GRID*GRID,C),
                   *(sub(mul(2*a*GRID*v,f),mul(a*v*v,g))
                     for v,(a,f,g) in zip(V,terms)))

def verify(c,w,extra=()):
    terms,ex=w
    assert len(ex)==len(extra) and all(type(v)==int and v>=0 for v in ex)
    u=zero
    for v,j,*args in terms:
        assert v>=0 and all(type(a)==int for a in (v,j,*args))
        u=add(u,mul(v,c.cut(j,args)))
    for v,W in zip(ex,extra):u=add(u,mul(v,W))
    return u[-1]+sum(-3*abs(b) if i in (2,3,7,8,9) else min(0,b)
                     for i,b in enumerate(u[:-1]))>0


def quartic(ds,N=30):
    """Supplementary quartic orbit of largest length < N."""
    K=Field(tuple(sorted(ds)))
    for w,n in rays(K,N,N,N):
        a=K.adjugate(w)
        if len(set(K.orbit(w)))<4:continue
        if any(K.sign(minus(w,g))<=0 for g in K.orbit(w)[1:]):continue
        lo=max(1,a[0]//(4*n)+1)
        for h in range(lo,N+1):
            if K.sign(minus(scale(ONE,N),scale(w,h)))<=0:break
            if n*h**4%K.disc:continue
            t=1-Fraction(a[0],4*n*h)
            if t<Fraction(1,5) or t>Fraction(3,5):continue
            f=tuple(Fraction(j,32*n*n*h*h) for j in fourier_num(K,a))
            if any(g*v>gcd(g,2) for g,v in zip(K.ds,f)):continue
            yield h,n,w,t,f

def pin(values,start=0):
    """A string is a lower bound on a length, an integer its exact value."""
    for j,z in enumerate(values,start):
        yield le(o[j],1,int(z))
        if type(z)==int:
            yield ge(o[j],1,z)


def items():
    for ds in FIELDS:
        if ds not in (FIELDS[0],FIELDS[1],FIELDS[4]):
            yield ('reject',ds), Poly(ds), ()
            continue
        c=Poly(ds)
        yield ('mass',ds), c, [le(s,1,5)]
        yield ('masshi',ds), c, [ge(s,3,5)]
        yield ('quartic',ds), Poly(ds,True), [le(o[0],1,30)]
        assert not list(quartic(ds))

        # Either two pairs, or one such pair and a rational pair.
        costs={0:(0,0,2),5:(5,GRID//5,2),8:(8,GRID//2,2),40:(40,9*GRID//10,2)}
        axes=[5] if ds[-1]==20 else [5,8,40]
        for g,h in combinations_with_replacement([0,*axes],2):
            if h==0 or (ds==FIELDS[0] and g==0 and h in (5,8)):continue
            yield ('pairs',ds,g,h), Poly(ds,False,[costs[g],costs[h]]), ()

        if ds==FIELDS[0]:
            for g,a in [(5,200),(5,555),(8,500),(8,888)]:
                c=Poly(ds,False,[(g,a*GRID//1000,2),(0,0,1),(0,0,1)])
                if a in (200,500):
                    tests=[(10,10),('12','12')]
                    if a==500:tests.extend([(4,4),(4,'20'),(8,8),(8,'16')])
                else:
                    tests=[(4,4),(4,'12'),(8,8),(8,'16')]
                for values in tests:
                    yield ('one',g,a,values), c, list(pin(values,1))
        c=Poly(ds,False,[(0,0,1)]*4)
        tests=[(4,'12','12','20'),(8,8,8,32)]
        if ds!=FIELDS[0]:
            tests.extend([(4,12,12,12),(8,8,8,8),(8,8,8,16),(8,8,8,24)])
        for values in tests:
            yield ('rational',ds,values), c, list(pin(values))


def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    witnesses=json.loads(Path(__file__).with_suffix('.json').read_text())
    for i,(name,c,e) in enumerate(items()):
        assert verify(c,witnesses[i],e),name
    assert i+1==len(witnesses)
    print(len(witnesses),'certificates. Quartic supplementary ordinary orbits: 0.')


if __name__=='__main__':
    run()
