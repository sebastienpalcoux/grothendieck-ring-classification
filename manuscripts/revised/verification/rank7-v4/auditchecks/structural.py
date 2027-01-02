"""Checks for §3, §4, and the order-3 and order-5 tests in the cyclic note.
All small group calculations are explicit, even without GAP.
"""
from itertools import product,combinations,combinations_with_replacement,permutations
from fractions import Fraction as Q
from collections import Counter
from number import solve,char
from inventory import I,catalogue
from groups import match

def three_moments():
    # Halfspaces are [c,S,V,U], nonnegative. Independently form every nonsingular intersection.
    planes=[(2,7,2,1),(2,-5,2,1)]
    for h in (1,-1):
        planes.extend([(1,2*h,h,2),(1,-h,h,-1)])
    def ok(x):
        return all(c+sum(a*b for a,b in zip(r,x))>=0 for c,*r in planes)
    vertices=set()
    for P in combinations(planes,3):
        A=[v[1:] for v in P]
        if not char(A)[-1]:continue
        u=solve(A,[-v[0] for v in P])
        if ok(u):vertices.add(u)
    # The polyhedron is bounded: |V|<=1, |U+S|<=1+V, |U-S|<=1-V.
    def pairs(p):return [(1,1),(-Q(1,p),1),(0,-Q(1,p-1)),(0,0)]
    val={(a*c*e,b*c*e,a*d*e) for (a,b),(c,d),e in product(pairs(2),pairs(3),(-Q(1,5),1))}
    assert all(ok(x) for x in val)
    assert vertices=={(1,1,1),(-Q(1,2),1,-Q(1,2)),(-Q(1,3),-Q(1,3),1),
                      (Q(1,6),-Q(1,3),-Q(1,2)),(0,-1,0)}<=val
    assert all(sum(c+sum(a*b for a,b in zip(r,x))==0 for x in vertices)>=3 for c,*r in planes)
    print('Six faces, five vertices, all 32 endpoint triples in their hull')
    # Act on P^1(Z/4Z), identified by primitive vectors up to a unit.
    def row(x,y):return min((x%4,y%4),((-x)%4,(-y)%4))
    Y={row(x,y) for x,y in product(range(4),repeat=2) if (x|y)&1}
    assert len(Y)==6
    # v = twice projection of delta_infty orthogonal to the mod 2 functions.
    def v(x,y):return (1 if not y%4 else -1) if not y%2 else 0
    def T(a):return row(a[0]+a[1],a[1])
    def S(a):return row(-a[1],a[0])
    def R(m,t):
        x,y=S(t)
        return S((x+m*y,y))
    def dot(A,B):return sum(A(t)*B(t) for t in Y)
    w=lambda x:v(*x)
    def project(F):return lambda x:Q(sum(F(z) for z in (x,T(x),T(T(x)),T(T(T(x))))),4)
    assert all(w(x)==w(T(x)) for x in Y)
    assert dot(w,w)==2
    for perm,l in [(S,0),(lambda t:R(2,t),-1),(lambda t:R(3,t),0),(lambda t:R(-3,t),0)]:
        assert all(project(lambda y:w(perm(y)))(x)==l*w(x) for x in Y)
    print('Point-mass projection on P^1(Z/4Z) gives the last vertex')

def exterior():
    # For a 2x2 or 3x3 symmetric nonnegative matrix with trace t and
    # squared trace norm h, the following exhausts the solutions.
    def sq(k,n):
        if k==0:
            if not n:yield ()
            return
        i=0
        while i*i<=n:
            for u in sq(k-1,n-i*i):yield (i,)+u
            i+=1
    def solutions(n,t,h,d):
        for ds in combinations_with_replacement(range(t+1),n):
            r=h-sum(x*x for x in ds)
            if sum(ds)!=t or r<0 or r%2:continue
            for u in sq(n*(n-1)//2,r//2):
                M=[[x*(i==j) for i in range(n)] for j,x in enumerate(ds)]
                for (i,j),x in zip(combinations(range(n),2),u):M[i][j]=M[j][i]=x
                if (-1)**n*char(M)[-1]==d:yield M
    for t in [0,2]:
        assert not list(solutions(2,t,t*t+4,-2))
    for t in [2,4]:
        assert list(solutions(2,t,t*t+8,-4))==[[[0,2],[2,t]]]
    assert not list(solutions(3,0,6,1))
    for h in (0,1):assert not list(solutions(3,1+h,7+h,-3*h))
    r=[]
    for m in [1,2]:
        for a,b,c,e in product(range(2*m+1),range(1,m+2),range(2*m+1),range(2*m+1)):
            if a+c+e==2*m and (c-e)**2==1 and (a-m)**2+2*b*b==m*m+1:r.append((m,a,b,c,e))
    assert r==[(1,1,1,0,1),(1,1,1,1,0)]
    assert all(a*d-b*c in (1,-1) for a,b,c,d in product((0,1),repeat=4) if (a*d-b*c)%2)
    print('Small exterior matrices, including rank-four Haagerup and adjoint levels 6,7,8, agree')

def orbits():
    for h,m in zip((2,3,4,5),(7,18,19,24)):
        p=h*(7-h)+1
        # All distinct subgroups of order h in (Z/p)^*.
        L={frozenset(pow(t,i,p) for i in range(h)) for t in range(1,p) if pow(t,h,p)==1}
        K,=[k for k in L if len(k)==h]
        orb=sorted({tuple(sorted(t*a%p for a in K)) for t in range(1,p)})
        assert len(orb)==7-h
        def prod(i,j):
            if min(i,j)<h:
                u=(i+j)%h if max(i,j)<h else max(i,j)
                return [int(k==u) for k in I]
            c=Counter((a+b)%p for a,b in product(orb[i-h],orb[j-h]))
            assert c[0] in (0,h)
            assert all(len({c[t] for t in u})==1 for u in orb)
            return [c[0]//h]*h+[c[r[0]] for r in orb]
        N=[[prod(i,j) for j in I] for i in I]
        z=match(N,catalogue[m-1]['N'])
        assert z
        print('Cyclic complement',h,'prime kernel',p,'row',m,'catalogue to orbits',z)
    # The sharp example of rank 19. a+bW <-> a+2b, W^2=W+1.
    def mul(a,b):
        c=a%2;d=a//2;e=b%2;f=b//2
        return ((c*e)^(d*f))+2*((c*f)^(d*e)^(d*f))
    def group(r,s):
        x,y,z=r;u,v,w=s
        return x^u,y^v,z^w^mul(x,v)
    def T(r):
        x,y,z=r
        return mul(2,x),mul(2,y),mul(3,z)
    def inv(r):
        x,y,z=r
        return x,y,z^mul(x,y)
    Y=set(product(range(4),repeat=3))
    unit=(0,0,0)
    assert all(group(r,inv(r))==unit and T(T(T(r)))==r for r in Y)
    assert all(T(group(r,s))==group(T(r),T(s)) for r,s in product(Y,repeat=2))
    assert all(group(r,group(s,t))==group(group(r,s),t) for r,s,t in product(Y,repeat=3))
    C={frozenset(group(h,group(r,inv(h))) for h in Y) for r in Y}
    assert Counter(map(len,C))=={1:4,4:15}
    assert [c for c in C if frozenset(map(T,c))==c]==[frozenset([unit])]
    print('Order 64, class sizes 1^4, 4^15, only the unit class fixed by scaling')

def five():
    pairs=[];examples=[]
    for f in range(6,11):
        for g in range(f,330*f//(66*(f-5)-f)+1):
            d=f*g-5*(f+g)
            if d<=0:continue
            assert f%d==g%d==0
            M=f*g//d
            pairs.append((f,g,M))
            for y in range(3,M):
                for x in range(2,y):
                    if 1+5*(x*x+y*y)==M and M%x==M%y==0:examples.append((M,x,y))
    assert pairs==[(6,31,186),(6,32,96),(6,33,66),(7,18,126)]
    assert examples==[(66,2,3)]
    # |A|<=5x and |B|<=5y. Unit extraction subsequently fails mod 11.
    sol=[(a,b) for a,b in product(range(-10,11),range(-15,16)) if 1+2*a+3*b==0 and abs(a)==abs(b)]
    assert sol==[(1,-1)] and all((2+2*a)%11 for a,b in sol)
    print('Order five, pairs',pairs,'last dimensions',examples,'orbit sums',sol,'fail mod 11')
if __name__=='__main__':
    three_moments();exterior();orbits();five()
