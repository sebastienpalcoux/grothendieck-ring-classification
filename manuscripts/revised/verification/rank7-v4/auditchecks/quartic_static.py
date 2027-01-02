"""Independent exact verification for the static and Fourier steps of Section 10.11.
Only the rational witness multipliers in boxes() are read as data. No imports
from the manuscript verifier. x,z,u,v,lambda have the meanings in the product bound.
"""
import ast
from fractions import Fraction as F
from itertools import combinations as comb, permutations as perm, product
from math import isqrt, gcd, lcm, prod
from pathlib import Path
import sys
if not __debug__:
    raise SystemExit('Enable assertions')
path=Path(sys.argv[1] if len(sys.argv)>1 else Path(__file__).resolve().parent.parent)/'checks'/'quartic.py'
s,q=F(11,20),F(3,10)
I=range(7)
J=range(1,7)
def dot(x,y):return sum(a*b for a,b in zip(x,y,strict=True))
def ceilroot(z):
    # strictly greater than square root even on perfect squares
    return F(1+isqrt(z*10**40//1),10**20)
rs5=ceilroot(F(1,5))
rs20=ceilroot(F(1,20))
def H(l,m):
    # quadratic mod 5. shell vertices at 2 and 3
    return max(1,max(abs(a*(b*l-1)-c*b*m)
                     for a,c in ((1,1),(-F(1,2),1),(0,-1),(0,0))
                     for b in (1,-F(1,3))))
def J2(l,j):return max(1,l*l+(1+j)**2,(l/3)**2+(1-j/3)**2)
l,m=F('1.5664'),F('.92918')
Wlo=(l*s+m*q+s-H(l,m)*rs5-2*max(2*m,ceilroot(J2(l,F(0))))*rs20)/4-F(1,10**12)
assert Wlo>F('.07924')
assert F('.2814')**2<Wlo-F('.00002')
assert 1/F('.2814')**2<F('12.63')
print('Strict lower bound on W, rounded down',Wlo*10**11//1,'/ 10^11')
A=(1,-1,-1,0,0,1,1);B=(1,-1,1,0,2,-1,0)
frames=[(A,B,(1,1,-1,2,0,-1,0)),(A,B,(1,1,1,-2,0,1,0))]
assert all([dot(r,t) for r in M for t in M]==[5,0,0,0,8,0,0,0,8] for M in frames)
def can(M,signed=False):
    a,b,c=M
    def sort(b,c):
        z=tuple(zip(a[1:],b[1:],c[1:]))
        if signed:
            z=[max(v,tuple(-u for u in v)) for v in z]
        return tuple(sorted(z))
    return min(sort(b,c),sort(c,b))
def projection(T):
    return [[F(i==j)-sum(F(t[i]*t[j],dot(t,t)) for t in T) for j in I] for i in I]
def enumeration():
    # Two sorted nonnegative possibilities up to sign, for norm 5 starting at 1.
    eights=[(1,)+w for w in product(range(-2,3),repeat=6) if dot(w,w)==7]
    signed=set()
    ordered=set()
    for a in ((1,2,0,0,0,0,0),(1,1,1,1,1,0,0)):
        for b,c in comb([r for r in eights if not dot(a,r)],2):
            if not dot(b,c):
                signed.add(can((a,b,c),True))
                for pair in ((b,c),(c,b)):
                    cols=list(zip(a[1:],pair[0][1:],pair[1][1:]))
                    ordered.add(tuple(sorted(max(v,tuple(-u for u in v)) for v in cols)))
    print('Signed column orbits without/with interchange of the eights',len(ordered),len(signed))
    choice=set()
    for columns in signed:
        if any((x-y)%2 for _,x,y in columns):continue
        rows=list(zip(*columns))
        if not any(tuple(dot(v,h) for v in rows)==(0,1,1) for h in product((-1,1),repeat=6)):continue
        for signs in product((-1,1),repeat=6):
            T=[(1,)+tuple(sig*u for sig,u in zip(signs,v)) for v in rows]
            if all(min(v[1:])<0<max(v[1:]) for v in T):choice.add(can(T))
    left=set()
    for columns in sorted(choice):
        T=[(1,)+tuple(v) for v in zip(*columns)]
        P=projection(T)
        G=[[P[i][j]-P[i][0]*P[0][j]/s for j in I] for i in I]
        if any(sum(G[i][j] for i in subset for j in subset)<(k*F('.2814'))**2
               for k in range(1,4) for subset in comb(J,k)):continue
        witnesses=[]
        for a,b,c in perm(J,3):
            for r in ((9,9,5),(9,12,2)):
                z=(a,b,c)
                Q=sum(u*v*G[x][y] for u,x in zip(r,z) for v,y in zip(r,z))
                if 23*Q<=2*sum(r)**2:witnesses.append((z,r,Q))
        assert witnesses
        left.add(columns)
        print('Oriented signed triple',columns,'witness',min(witnesses))
    assert len(ordered)==11 and len(signed)==7 and len(choice)==42 and len(left)==4
    assert {z for z in left if tuple(map(sum,zip(*z)))==(0,1,1)}==set(map(can,frames))
    assert F(2,23)+F('.00002')<F('.08701')
    print('Before/after short subsets/positive indicator',len(choice),len(left),len(frames))
def rows():
    tol=F(1,10**10)
    # Use the exact quadratic bound, then check the faithful norms
    # at the external program's rational directions. Round more tightly
    # than the original without changing those directions.
    for a,b,h in ((F(11,3),F(2,3),2),(F(1),F(1),1),(F(1),F(-2),2),(-F(1,3),-F(1,3),1)):
        assert H(a,b)==h
        yield [-2*a,0,-2*b,0,-1],rs5*h-a*s-b*q+tol
    for l,j in [('1.2','0'),('1.8','0'),('1.35','-.6075'),('18','4'),('2','0'),('2.25','1'),('10','8')]:
        l,j=F(l),F(j)
        z=J2(l,j)
        H0=F(isqrt(z*10**20//1)+1,10**10)
        for a,b in [(0,0),(5,0),(-5,0),(4,3),(3,4),(4,-3),(3,-4)]:
            m,n=H0*a/10,H0*b/10
            assert H0**2>=max(z,4*(m*m+n*n))
            yield [2*l,2*j,2*m,2*n,1],4*F('.08701')-s+2*H0*rs20+tol
def prices():
    tree=ast.parse(path.read_text())
    weights,=[ast.literal_eval(n.value) for n in ast.walk(tree)
              if isinstance(n,ast.Assign) and isinstance(n.targets[0],ast.Name) and n.targets[0].id=='wit']
    prices=list(rows())
    assert len(prices)==53
    gaps=[]
    for k,(bound,row) in enumerate(zip((-167,198,-49,149,8,72,37,37),weights,strict=True)):
        assert all(0<i<10**9 for _,i in row)
        a=[sum(prices[i][0][j]*F(c,10**6) for i,c in row) for j in range(5)]
        a[k//2]+=(-1)**k
        B=7*sum(map(abs,a))+sum(prices[i][1]*F(c,10**6) for i,c in row)
        assert B<F(bound,1000)
        gaps.append((F(bound,1000)-B)*10**9//1)
    print('Eight LP margins in billionths, rounded down',gaps)
    assert F(29,5)-F('.072')**2/F('.167')-2*F('.173')**2/F('.101')>5
    assert (ceilroot(6)-2*F('.2814'))**2<5

# Use the ambient exterior algebra directly, not the projector-minor
# implementation in the manuscript.
def sign(v):
    return (-1)**sum(x>y for i,x in enumerate(v) for y in v[i+1:])
def norm(v):return sum(z*z for z in v.values())
def contract(beta,U):
    return {T: sign(U+T)*beta[tuple(sorted(U+T))]
            for T in comb([i for i in I if i not in U],4-len(U))}
def wedge(X,Y):
    result={}
    for u,v in product(X,Y):
        if not set(u)&set(v):
            z=tuple(sorted(u+v))
            result[z]=result.get(z,0)+sign(u+v)*X[u]*Y[v]
    return result
def exterior(T):
    beta={}
    for u in comb(I,4):
        c=[i for i in I if i not in u]
        h=sum(sign(u+q)*prod(v[x] for v,x in zip(T,q)) for q in perm(c))
        assert h%2==0
        beta[u]=h//2
    assert norm(beta)==80 and gcd(*beta.values())==1
    P=projection(T)
    triple=[norm(contract(beta,w)) for w in comb(J,3)]
    assert all(triple)
    M=lcm(40,*triple,*(P[i][i].numerator for i in J))
    assert all(40%P[i][j].denominator==0 for i,j in product(I,repeat=2))
    fs=[]
    for p,q0 in comb(comb(J,2),2):
        U,V=contract(beta,p),contract(beta,q0)
        a,b=norm(U),norm(V)
        c=sum(U[x]*V.get(x,0) for x in U)
        W=norm(wedge(U,V))
        f=(a*b+c*c-W)**2-4*a*b*c*c
        assert a*b*f
        fs.append(f)
    L=lcm(*fs)
    print('Triple range and 105 pair resultants',min(triple),max(triple),len(fs),'M, L',M,L)
    assert M==18480 and L<10**29 and 10**(300-11*16)>M**14*L**2
if __name__=='__main__':
    enumeration()
    prices()
    for T in frames:exterior(T)
