"""Exact two-moment exclusions for parameters (44,44,46,46) and (8,16,34,71)."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import gcd,isqrt,lcm
from pathlib import Path
import json
PAIRS = list(combinations_with_replacement(range(5), 2))


def determinant(rows):
    if not rows:
        return 1
    return sum(
        (-1)**i * a * determinant([row[:i] + row[i+1:] for row in rows[1:]])
        for i, a in enumerate(rows[0]) if a
    )


CASES=[((44,44,46,46),(2,1,1,15),3,12),((8,16,34,71),(1,2,1,6),13,13)]
ROOT=Path(__file__).resolve().parent

def positive(a,b,rad):
    if b==0:return a>0
    if a==0:return b>0
    if (a>0)==(b>0):return a>0
    return a*a>rad*b*b if a>0 else a*a<rad*b*b

def character(c,a):
    if c==12:return {1:1,5:-1,7:-1,11:1}.get(a%12,0)
    if c==13:return 0 if a%13==0 else (1 if a%13 in (1,3,4,9,10,12) else -1)
    raise ArithmeticError('unexpected conductor')

def trace_pair(c,rad,primes):
    def trace(n,a):
        g=gcd(n,a);n//=g;a//=g
        pp=[p for p in primes if n%p==0];phi=n
        for p in pp:phi=phi//p*(p-1)
        value=0 if any(n%(p*p)==0 for p in pp) else F((-1)**len(pp),phi)
        b=0
        if n%c==0:
            ell=n//c
            if gcd(ell,c)==1 and not any(ell%(p*p)==0 for p in primes):
                b=F(isqrt(c//rad)*(-1)**sum(ell%p==0 for p in primes)*character(c,a*ell),phi)
        return value,b
    conductor=1
    for p in primes:conductor*=p
    bound=2*lcm(c,conductor)
    return sorted({(trace(n,a),trace(n,2*a)) for n in range(1,bound+1) if bound%n==0
                   for a in range(1,n+1) if gcd(n,a)==1}|{((0,0),(0,0))})

def systems(rules, parameters, rad, conductor):
    d,m,n,z=parameters; a,b,c,e=rules; t=4//d;S=m*m+n*n; Q=4*S+t*t;f=4+d*d*S
    la=z*Q//2;lb=isqrt(Q*(z*z*Q+4)//rad)//2
    assert (2*lb)**2*rad==Q*(z*z*Q+4) and 2*la==z*Q
    X=((n*la-m*t)//S,n*lb//S);Y=((m*la+n*t)//S,m*lb//S)
    mul=lambda v,w:(v[0]*w[0]+rad*v[1]*w[1],v[0]*w[1]+v[1]*w[0]);norm=lambda v:v[0]*v[0]-rad*v[1]*v[1]
    def divides(v,w): # v/w integral over Z using its trace and norm
        den=norm(w)
        return (2*(v[0]*w[0]-rad*v[1]*w[1]))%den==0 and norm(v)%den==0
    D=(4+mul(X,X)[0]+mul(Y,Y)[0],mul(X,X)[1]+mul(Y,Y)[1]);vac=(1+z*la,z*lb)
    pp=[2,3,13];nn=norm(D)
    for p in pp:
        while nn%p==0:nn//=p
    assert nn==1
    traces=trace_pair(conductor,rad,pp); signs=[((1,0),(1,0)),((-1,0),(1,0))]
    def dim(v):return sum(v[:3])+v[3]*X[0]+v[4]*Y[0],v[3]*X[1]+v[4]*Y[1]
    tensor=[[[0]*6 for _ in range(6)] for _ in range(6)]
    for i,j in product(range(4),repeat=2):tensor[i][j][i^j]=1
    for g,j in product(range(4),[4,5]):tensor[g][j][j]=tensor[j][g][j]=1
    tensor[4][4]=[1]*4+[a,b];tensor[4][5]=tensor[5][4]=[0]*4+[b,c];tensor[5][5]=[1]*4+[c,e]
    gram=[[sum(M[i][l]*M[j][l] for l in range(6) for M in tensor)for j in range(6)]for i in range(6)]
    cols=[v for v in product(range(3),repeat=4)if sum(v)==2];seen=set()
    for original in product(cols,repeat=3):
        M=list(zip(*original));ss=list(map(sum,M));v=M[-1]
        if any(ss[i]!=2+2*v[i]-sum(v) for i in range(3)):continue
        if any(2*(M[i][j]-M[j][i])!=ss[i]-ss[j] for i,j in [(1,0),(2,0),(2,1)]):continue
        low=[(1,0,0,0,0,0),(1,0,0,0,n*z,m*z)]
        for i,row in enumerate(M):
            h=4 if i<3 else f;T=1+sum(row);den=h*(X[0]*Y[1]-Y[0]*X[1]);
            r=(D[0]-T*h)*Y[1]-D[1]*Y[0];l=D[1]*X[0]-(D[0]-T*h)*X[1]
            if r%den or l%den or min(r//den,l//den)<0:break
            low.append((1,*row,r//den,l//den))
        if len(low)!=6:continue
        rem=[[gram[i][j]-sum(y[i]*y[j] for y in low)for j in range(6)]for i in range(6)]
        if any(rem[0]) or min(map(min,rem))<0:continue
        rem=[row[1:]for row in rem[1:]]
        if any(determinant([[rem[i][j] for j in I] for i in I])<0 for mask in range(1,32)for I in [[i for i in range(5)if mask>>i&1]]):continue
        lm=[tuple(sum(w[i+1]*(dim(w[1:])[j]+(j==0)) for w in low)for j in [0,1])for i in range(5)]
        from itertools import permutations
        # Simultaneously permute the three nonunit invertibles. The indicator equations and character list are invariant.
        code=min(tuple(rem[g[i]][g[j]]for i,j in PAIRS)+tuple(k for i in g for k in lm[i]) for p in permutations(range(3))for g in [p+(3,4)])
        if code in seen:continue
        seen.add(code)
        high={}
        for w in product(*[range(1+isqrt(rem[i][i]))for i in range(5)]):
            if not any(w) or any(w[i]*w[j]>rem[i][j]for i,j in PAIRS):continue
            h=sum(w[:3]); V=dim(w);hat=mul(vac,(V[0],-V[1]));sign=1 if positive(*hat,rad)else -1
            if h and sign<0:continue
            C=sign*(m*w[3]-n*w[4]);den=n*X[1]+m*Y[1];r=n*sign*hat[1]+Y[1]*C;l=m*sign*hat[1]-X[1]*C
            if r%den or l%den or min(r,l)<0:continue
            u=(*w[:3],r//den,l//den)
            if dim(u)!=(sign*hat[0],sign*hat[1]):continue
            rat=[(2*w[i]-h,4)for i in range(3)]+[(h+d*(m*w[3]-n*w[4]),f)]
            if not all(divides((D[0]*j,D[1]*j),(f0*V[0],f0*V[1]))for j,f0 in rat):continue
            if divides(hat,V):high[w]=u
        matrix=[]
        for w,u in high.items():
            if u<w or high.get(u)!=w:continue
            group=[w] if w==u else[w,u];quad=[sum(v[i]*v[j]for v in group)for i,j in PAIRS]
            for trace in (signs if any(w[:3])else traces):
                column=quad.copy()
                for tau in trace:
                    ds=[mul(dim(v),tau)for v in group]
                    for i in range(5):column.extend(sum(v[i]*dg[j]for v,dg in zip(group,ds))for j in [0,1])
                matrix.append(column)
        for sx,sy in product((-1,1),repeat=2):
            target=[rem[i][j]for i,j in PAIRS]
            for j in [1,2]:
                eps=(0,0,0,0,0) if j==1 else (1,1,1,sx,sy)
                for i in range(5):target.extend(eps[i]*w-u for w,u in zip(D,lm[i]))
            yield matrix,target

def check():
    rays=json.loads((ROOT/'extra_rays.json').read_text())
    for case,witness in zip(CASES,rays,strict=True):
        for (matrix,target),v in zip(systems(*case),witness,strict=True):
            assert len(v)==35 and sum(a*b for a,b in zip(target,v))<0
            assert all(sum(a*b for a,b in zip(col,v))>=0 for col in matrix)
        print('Verified',case[0],len(witness),'systems')

if __name__=='__main__':check()
