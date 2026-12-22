"""Signed rational codegrees with a small pair at a generator."""
from collections import Counter
from functools import cache
from math import isqrt
from quarticsignedrows import shapes, data, matrix, factor, residues
from quarticsignedcycle import R, E, L, mul, div, sq, root

@cache
def alternatives(f,m,N,T):
    D=Counter()
    for k,u in zip(f,m):
        for p,e in factor(k).items():
            D[p]+=e*u
    W={p for h,u in zip(f,m) if u>1 for p in factor(h)}
    odd={p for p,r in D.items() if r%2 and p!=2}-W
    return [(b,k,l) for b,k,l in ((15,366,731),(17,344,687),(16,570,708),(20,545,633))
            if 1000*T<=k*N and odd<={{15:5,17:17,16:2,20:5}[b]}]

def tags(fs,N,T):
    f=Counter(fs)
    allowed=alternatives(tuple(f),tuple(f.values()),N,T)
    if any(b%2 for b,k,l in allowed):
        yield 5
    if any(b%2==0 for b,k,l in allowed):
        yield 8

def first():
    c=Counter()
    out=[]
    for f,m,N,T,D in shapes(tags):
        c['shape']+=1
        for d,K,B,S,Q in data(f,m,N,T,D):
            ls=[b for b,k,l in alternatives(f,m,N,T)
                if b%2==d%2 and Q*1000<=k*N and (T+Q)*1000<=N*l]
            if not ls:
                continue
            c['column']+=1
            if not residues(f,m,N,B):
                continue
            c['local']+=1
            if not matrix(f,m,N,T,d,K,B,S,Q):
                continue
            c['matrix']+=1
            if f[0]==6 and m[0]==3:
                assert K[0]==4 and K[1]+2>0
                continue
            for b in ls:
                assert b in (16,20) and max(m)<=3
                out.append((b,N,T,S,Q,f,m,B))
    print('Cyclic lengths, columns, residues and completions',
          *(c[k] for k in ('shape','column','local','matrix')))
    return out

def products(f,m,N,B):
    # Least positive representatives of N H modulo N.
    P={0}
    for i,j,k in zip(f,m,B):
        if k==j or j==1:
            opts={k*k//j}
        else:
            assert j==2 or (j,k)==(3,4)
            a=k-j+2
            opts={u*u+(a-u)**2+j-2 for u in range(1,a)}
            for u in range(1,(a*a-1)//4+1):
                l=a*a-4*u
                if isqrt(l)**2!=l:
                    opts.add(2*u+j-2)
        P={(x+y*(N//i))%N for x in P for y in opts}
    return sorted(N-h for h in P)

def stage(b,t,s,q,z,Z):
    y,Y=t-Z-1,t+1-z
    F=root((sq(t)+sq(max(t-2*Z,0)))//2)
    M=(2*R-mul(root(b*R),F+div(q,root(2*R)+1)))//b+E
    D=R//5+E if b==20 else (2*R-mul(root(8*R),max(t-2*Z,0)))//8+E
    if M<0 or D<0:
        return
    w,W=max(0,(s-root(D)-1)//2-E),root(M)+1
    if w<=W:
        assert y>R//5 and 10*z>R and (4 if b==16 else 2)*z>Y
        assert (Y-z)*(s+1)<2*R*z
        yield y,Y,M,D,w,W

def bound(b,t,s,q,z,Z,y,Y,M,D,w,W,n,unit,h):
    # h <= H < h+1/R in real notation.
    I=root(M-sq(w))+2
    J=(s-W-I)//2-E
    K=(s+1-w+I)//2+E
    assert J>R//20
    B,C=div(w,Y),div(W,y)+1
    assert C<R
    rad=D-sq(max(0,s-2*W))+E
    assert rad>=0
    A=C
    if R-s-1-root(rad)-1-2*I>R//10000:
        A=sq(C)+E
    i=div(z,Y) if unit else 0
    j=min(R,div(Z,y)+1) if unit else div(mul(382*L,Z)+1,y)+1
    S=s+n*R
    if n*z*R>(s+1)*(Y-z):
        return False
    if mul(i,J)+y*J//Z>S+E or mul(j,K)+Y*K//z+mul(Z,A)+E<S:
        return False
    if h>mul(C,S+s-mul(t,B))+E:
        return False
    if h+E<mul(B,S+mul(R-j,J)):
        return False
    if h>mul(C,S+mul(R-i,K))+mul(A,K-mul(z,B)+mul(j,K))+E:
        return False
    if unit and n==0:
        # 2 y z(w-z a) = (y-z)((y-z)(s-w)+t(k-J)) up to the tiny pair.
        v=J-mul(Z,C)+mul(i,J)
        u=K-mul(z,B)+mul(j,K)+1
        if v>0:
            A=min(A,div(h-mul(B,S+mul(R-j,J))+E,v)+1)
        assert u>0 and A>=0
        a=max(0,div(h-mul(C,S+mul(R-i,K))-E,u))
        if a>A:
            return False
        d=max(y-Z,0)
        F=Y-z
        if 2*y*z*(w-mul(Z,A)-E)>F*(F*(s+1-w)+(t+1)*I)+E*R*R:
            return False
        if 2*Y*Z*(W-mul(z,a)+E)<d*(d*(s-W)-(t+1)*I)-E*R*R:
            return False
    return True

def refine(row,z,Z,w,W,depth,c):
    b,N,T,S,Q,f,m,B=row
    t,s,q=[x*R//N for x in (T,S,Q)]
    for y,Y,M,D,g,G in stage(b,t,s,q,z,Z):
        w=max(w,g)
        W=min(W,G)
        if w>W:
            continue
        if depth==0:
            c['intervals']+=1
        for n in (0,1):
            for unit in (False,True):
                for p in products(f,m,N,B):
                    for h in range(p*R//N,4*R,R):
                        if not bound(b,t,s,q,z,Z,y,Y,M,D,w,W,n,unit,h):
                            continue
                        c[depth]+=1
                        if depth==2:
                            print(row,z,Z,w,W,n,unit,h)
                            raise AssertionError
                        a=(Z-z)//5
                        e=(W-w)//5
                        for i in range(5):
                            for j in range(5):
                                refine(row,z+i*a,z+(i+1)*a if i<4 else Z,
                                       w+j*e,w+(j+1)*e if j<4 else W,depth+1,c)
                        return

def run():
    rows=first()
    print('Cyclic remaining rows by conductor',sorted(Counter(r[0] for r in rows).items()))
    c=Counter()
    for row in rows:
        b,N,T,S,Q,f,m,B=row
        t,s,q=[x*R//N for x in (T,S,Q)]
        for z in range(0,t//2+1,2*L):
            Z=z+2*L
            for y,Y,M,D,g,G in stage(b,t,s,q,z,Z):
                for w in range(g//(2*L)*(2*L),G+1,2*L):
                    refine(row,z,Z,w,w+2*L,0,c)
    print('Generator, initial rectangles and successive survivors',
          c['intervals'],*(c[i] for i in range(3)))
    assert c[2]==0

if __name__=='__main__':
    run()
