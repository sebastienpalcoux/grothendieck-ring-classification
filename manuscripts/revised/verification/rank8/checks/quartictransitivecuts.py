"""Exact supporting planes for the final transitive signed calculation."""
from math import isqrt, gcd
from itertools import combinations_with_replacement

FIELDS=[(5,8,40),(8,5,40),(5,12,60),(5,13,65),(5,20,20),(5,15,15)]
GRID=10**9
D=GRID**3
Z=range(20)
def add(*vs):
    return tuple(map(sum,zip(*vs)))
def mul(a,v):
    return tuple(a*x for x in v)
def sub(v,w):
    return add(v,mul(-1,w))
ev=[tuple(int(i==j) for i in Z) for j in Z]
zero=(0,)*20
one=ev[-1]
q=(zero,zero,ev[0],ev[1])
y=(zero,zero,ev[2],ev[3])
r=(ev[17],*ev[4:7])
z=(ev[18],*ev[7:10])
p=(zero,*ev[10:13])
o=ev[13:17]
s,t,Q=map(lambda v:add(*v),(p,q,y))
def mode(ds,v,j,gen=False):
    if gen:
        if j==1:return [sub(add(v[0],v[2]),add(v[1],v[3]))]
        return [sub(v[0],v[2]),sub(v[1],v[3])]
    if ds[1]==ds[2] and j>1:return [sub(v[0],v[1]),sub(v[2],v[3])]
    return [sub(mul(2,add(v[0],v[j])),add(*v))]
def le(v,k=0,u=1):
    return sub(mul(D*u,v),mul(D*k,one))
def ge(v,k=0,u=1):
    return mul(-1,le(v,k,u))

class Poly:
    def __init__(self,ds,trans=False,blocks=(),gen=False):
        assert not (trans and blocks)
        self.ds=ds;self.rows=[];self.cones=[]
        def row(v):
            self.rows.append(le(v))
        def eq(v):
            row(v);row(mul(-1,v))
        def form(terms,c):
            self.cones.append((terms,c))
        for v in p[1:]:row(mul(-1,v))
        for v in q[2:]:self.rows.append(ge(v,1,10**5))
        for v in r[1:]:row(sub(r[0],v))
        self.rows.append(ge(r[0]))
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
        form([(GRID,v,w) for v,w in zip(y[2:]+z,q[2:]+r)],mul(8*GRID,one))

        for j,g in enumerate(ds,1):
            faithful=ds[1]==ds[2] and j>1
            if j==3 and faithful:continue
            A,Y,R,W,P,O=[mode(ds,v,j,gen) for v in (q,y,r,z,p,o)]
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
            # Slacks 10^-7 and 10^-6 respectively after division by g.
            def test(bound,X):
                form(X,mul(bound*GRID//g+GRID//10**7+1,one))
            def extra(X,sign):
                # 2 ||C||^2 <= 2/g - sign/sqrt(g) plus slack.
                a=isqrt(GRID*GRID//g)
                form([(2*t,u,v) for t,u,v in X],sub(mul(2*GRID//g+GRID//10**6,one),mul(a,sign)))
            test(gcd(g,4),AX)
            test(gcd(g,4),BX)
            test(gcd(g,2),CX)
            test(4,AX+scaled(2))
            if g%2==0:
                for sig in [-1,1]:
                    test(4,comb(sig)+scaled(2))
                    for sig2 in [-1,1]:
                        a=isqrt(GRID*GRID//g)
                        form(CX,sub(mul(2*GRID//g+GRID//10**6,one),
                                    mul(a,add(mul(sig,A[-1]),mul(sig2,Y[-1])))))
            elif faithful and ds[0]==5:  # eta(2) = +/- i
                for sig in [-1,1]:
                    test(2,comb(sig))
                    test(4,comb(sig)+scaled(2))
                if gen:continue
                for i,h,l in [(1,0,1),(0,1,1),(3,4,5),(4,3,5),(5,12,13),(12,5,13)]:
                    a=isqrt(GRID*GRID//g)
                    for sig in [-1,1]:
                        for sig2 in [-1,1]:
                            form(scaled(2*l),sub(mul(l*(2*GRID//g+GRID//10**6),one),
                                        mul(a,add(mul(sig*i,A[-1]),mul(sig2*h,Y[-1])))))
            else:
                assert not faithful or g==17
                sig=1 if g%8==5 or (g==17 and faithful) else -1
                test(4,comb(sig)+scaled(4))
                test(4,comb(-sig))
                for v in [-1,1]:extra(CX,mul(v,add(A[0],mul(sig,Y[0]))))

    def cut(self,j,V):
        if j<0:
            assert 0<-j<=len(self.rows) and not V
            return self.rows[-j-1]
        assert j<len(self.cones)
        terms,C=self.cones[j]
        assert 0<=j and len(V)==len(terms)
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
    return u[-1]+sum(-3*abs(b) if i in (2,3,7,8,9,18) else min(0,b)
                     for i,b in enumerate(u[:-1]))>0


