"""The last rational supplementary lengths 8,8,8,16. Exact calculations."""
from itertools import product, combinations
from math import isqrt
from fractions import Fraction as F
from quarticonepair import matrices, compatible, B, I, EDGES
from quarticfour import positive

S=9*10**9//16
Q=10**9//4
R=10**9
BOUND=4*100000010-S
FIELDS=((5,8,40),(8,12,24),(12,21,28))


def twenty():
    def mul(x,y):
        v=[0]*7
        for i,j in product(range(4),repeat=2):
            v[i+j]+=x[i]*y[j]
        for i in (6,5,4):
            v[i-4]-=5*v[i]
            v[i-2]+=5*v[i]
        return tuple(v[:4])

    def trace(x):
        return 4*x[0]+10*x[2]

    one=(1,0,0,0)
    xs=((0,1,0,0),(0,-3,0,1),(0,-1,0,0),(0,3,0,-1))
    G=[]
    for x in xs:
        G.append((one,x,mul(x,x),mul(x,mul(x,x))))
    n=0
    for z in product(range(8),repeat=4):
        if trace(z)%8==0:continue
        a,b,c=[tuple(sum(i*j for i,j in zip(z,row))%8
                       for row in zip(*g)) for g in G[1:]]
        r=mul(a,mul(b,c))
        if mul(r,z)[0]%8!=5:continue
        n+=1
        assert any(trace(mul(r,g))%16!=4 for g in (a,b,c))
    return n


def vertices(d):
    # Rational outer approximation. All three coordinates have scale 6R.
    j=6 if d in (28,40) else -6
    if d==5:
        p=((6,-6,-6),(-2,2,-6),(-3,-6,3))
    elif d==21:
        p=((6,-6,0),(-3,-6,0),(0,0,9))
    elif d%3==0:
        p=((6,0,0),(0,12,0),(0,0,9))
    else:
        p=((6,0,j),(-2,0,j),(0,12,0))
    r=isqrt(R*R//d)+1
    return [tuple(i*r*s for i in a) for a in p for s in (1,-1)]


def det(A):
    if len(A)==2:
        (a,b),(c,d)=A
        return a*d-b*c
    (a,b,c),(d,e,f),(g,h,i)=A
    return a*(e*i-f*h)+b*(f*g-d*i)+c*(d*h-e*g)


def scan(D):
    # Three convex combinations, two or three more active equations.
    P=[vertices(d) for d in D]
    V=set()
    for n in (2,3):
        # Choose three basic columns plus n additional ones.
        for m in product((1,2,3,4),repeat=3):
            if sum(m)!=n+3:continue
            blocks=[list(combinations(p,k)) for p,k in zip(P,m)]
            for T in product(*blocks):
                A=[tuple(x-y for x,y in zip(row[:n],t[0])) for t in T for row in t[1:]]
                h=det(A)
                if not h:continue
                b=tuple(6*x-sum(t[0][i] for t in T)
                        for i,x in enumerate((-S,-Q,BOUND)[:n]))
                r=[det(A[:i]+[b]+A[i+1:]) for i in range(n)]
                if h<0:h=-h;r=[-x for x in r]
                if min(r)<0:continue
                L=[]
                for t in T:
                    w,r=r[:len(t)-1],r[len(t)-1:]
                    if sum(w)>h:break
                    L.append([sum(i*j for i,j in zip(row,[h-sum(w)]+w))
                              for row in zip(*t)])
                else:
                    if sum(row[2] for row in L)>6*h*BOUND:continue
                    V.add(tuple(F(x,6*R*h) for row in L for x in row))
    assert V
    E=[]
    W=[]
    for v in V:
        a,b,c=v[0::3],v[1::3],v[2::3]
        assert sum(a)==-F(9,16) and sum(b)==-F(1,4)
        p=[(x+F(9,16))/2 for x in a]
        y=[(x+F(1,4))/2 for x in b]
        assert min(p)>F(13,100)
        E.append(sum(z*z/u for z,u in zip(y,p)))
        W.append((F(9,16)+sum(c))/4)
    return (len(V),int(10**5*min(W)),1+int(10**5*max(E)),
            1+int(10**5*max(e-2*w for e,w in zip(E,W))))


def squares():
    n=(8,8,16)
    w=(2,0,4)
    ok=[]
    count=0
    for M in matrices(n):
        if any((x-y)%2 for i,j in EDGES for x,y in zip(M[i],M[j])):continue
        for N in matrices(n,M,w):
            if any((n[i]//B[i]*M[i][j]+n[k]//B[k]*M[k][j]
                    -2*(N[i][j]-N[k][j]))%8 for i,k in EDGES for j in I):
                continue
            if not compatible(n,M,N,w):continue
            count+=1
            if all(positive([[(i==j)*16//B[i]+(N[i][j]+k*M[i][j])*(16//n[i])
                              for j in I] for i in I]) for k in (-2,2)):
                ok.append((M,N))
    assert ok==[(((2,0,0),(0,0,4),(0,8,4)),((0,0,0),(0,8,0),(0,0,0)))]
    return count


def extend(rows,h,c,real):
    # Lexicographic order within each block of equal earlier columns.
    same={i for i in range(1,7) if all(v[i-1]==v[i] for v in rows)}
    r=[0]*7
    left=[tuple(sum(x*x for x in v[i:]) for v in rows) for i in range(8)]

    def fill(i,m,t,b):
        if (7-i)*m<t*t:return
        if any(x*x>m*y for x,y in zip(b,left[i])):return
        if i==7:
            if not m:yield rows+(tuple(r),)
            return
        q=isqrt(m)
        start=max(-q,r[i-1]) if i in same else -q
        step=2 if len(rows)>1 else 1
        if step==2:start+=(rows[1][i]-start)%2
        for x in range(start,q+1,step):
            r[i]=x
            yield from fill(i+1,m-x*x,t-(x if i>=2 or real else 0),
                            tuple(z-x*v[i] for z,v in zip(b,rows)))
    return fill(0,h-1,c-1,(0,)+(-1,)*(len(rows)-1))


def tails(real):
    J=(1,-1,0,0,0,0,0)
    A=[(J,)]
    for h,c in ((4,2),(8,0),(16,4)):
        A=[b for a in A for b in extend(a,h,c,real)]
    if real:return sorted(rows[1:] for rows in A)
    return sorted({tuple(v if rows[-1][0]>=0 else tuple(-x for x in v[:2])+v[2:]
                         for v in rows[1:]) for rows in A})


def run():
    print("Final rational lengths, residues of nonzero trace mod 8 at twenty",twenty())
    for D in FIELDS:
        row=scan(D)
        assert row[1]>=7881 and row[2]<22800 and row[3]<4000
        print("  scaled bounds",D,row)
    for real in (True,False):
        rows=tails(real)
        print("  tails",8 if real else -8,len(rows))
        for row in rows:print("   ",*row)
    print("  orbit matrices before positivity",squares(),"after",1)


if __name__=="__main__":run()
