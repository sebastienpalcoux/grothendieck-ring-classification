"""Two golden pairs at distinct-support rational four-rows."""
from itertools import product
from math import isqrt,gcd
from fractions import Fraction as F
from collections import Counter
from functools import reduce
from verify_golden_common_heights import dot,quadratic_pairs
from verify_golden_common import plus,mul,conj,scale,power

def shapes():
    pairs=[(-1,-1),(-1,1),(1,1)]
    for s,(a,b),(c,d) in product((-1,1),pairs,pairs):
        yield ((1,s,a,b,0,0),(1,-s,0,0,c,d))

def vector(r,v,ss,x,y):
    A,B=r
    return (v,ss,x,-A[3]*(v+A[1]*ss+A[2]*x),y,-B[5]*(v+B[1]*ss+B[4]*y))

def shell(r,v,j,par=None):
    A,B=r
    for ss in range(-isqrt(j),isqrt(j)+1):
        if par is not None and ss%2!=par[1]%2:continue
        target=j-v*v-ss*ss
        if target<0:continue
        xs={};m=isqrt(target)
        for x in range(-m,m+1):
            e=-A[3]*(v+A[1]*ss+A[2]*x);summ=x*x+e*e
            if summ>target or par is not None and ((x-par[2])%2 or (e-par[3])%2):continue
            xs.setdefault(summ,[]).append((x,e))
        for y in range(-m,m+1):
            z=-B[5]*(v+B[1]*ss+B[4]*y)
            if par is not None and ((y-par[4])%2 or (z-par[5])%2):continue
            for x,e in xs.get(target-y*y-z*z,[]):
                yield (v,ss,x,e,y,z)

def check_rows(L,y,N):
    J=((L-y)//2,y); Ji=scale(conj(J),F(1,N)); h=F(1,2)-F(L,N)
    counts=Counter(); obstructions=Counter()
    for r in shapes():
        rs,rt=r
        bs=list(shell(r,0,L//80)); aa=J[0]-L//5
        if not bs or aa<0:continue
        As=list(shell(r,1,aa,rt))
        for b0 in bs:
            B=tuple(4*x for x in b0)
            for A in As:
                if 2*dot(A,B)!=y-L//5:continue
                counts['rows']+=1
                chi=list(zip(A,B))
                dirs=[vector(r,0,*c) for c in ((1,0,0),(0,1,0),(0,0,1))]
                X=[dot(A,d) for d in dirs];Y=[dot(B,d) for d in dirs]
                vi=[X[(i+1)%3]*Y[(i+2)%3]-X[(i+2)%3]*Y[(i+1)%3] for i in range(3)]
                v=vector(r,0,*vi);gg=reduce(gcd,v)
                assert gg
                if max(v)<=0:v=tuple(-z for z in v)
                if min(v)<0:continue
                counts['positive directions']+=1
                part=[mul(z,Ji) for z in chi]
                H=[(F(i==0)-F(rs[i]+rt[i],4)-2*x-b)/h for i,(x,b) in enumerate(part)]
                fixed=[(hi,chi[i]) for i,(vi,hi) in enumerate(zip(v,H)) if not vi and i]
                assert len(fixed)==1
                hi,(a,b)=fixed[0];assert b==0
                obstructions[hi,abs(a)]+=1
                assert hi<=0 or hi==1 and abs(a)>1
    return counts,obstructions

def compressed_rows():
    def positive(a,b,c):return a>=0 and c>=0 and a*c>=b*b
    rows=[]
    for k,l,z in product(range(-2,3),range(-2,3),range(-4,5)):
        r,t=2-2*k-z,2-2*l-z
        if r%2 or z%2:continue
        C=(1,1,k,k,r,z);E=(1,1,l,l,z,t)
        a,b,c=dot(C,C),dot(C,E),dot(E,E)
        if not positive(16-a,-b,16-c):continue
        if not positive(4*r+16-2*a,4*z-2*b,4*t+16-2*c):continue
        rows.append((k,l,r,z,t))
    assert {(k,l) for k,l,r,z,t in rows}=={(0,0),(0,1),(1,0),(1,1)}
    assert [x for x in rows if (x[0] or x[1]) and x[3]%4==2 and (2*x[0]+x[3])%4==0]==[(1,1,2,-2,2)]

def check():
    from verify_golden_common_finite import fdims
    compressed_rows()
    def local(L,y,N):
        return L%160==80 and N%128==64 and y%8==0
    large=[p for p in quadratic_pairs(F(250000)) if local(*p)]
    finite=[(p,n) for p,D,n,h in fdims(Dbound=250000) if local(*p)]
    assert large==[(80,32,320),(240,96,2880)]
    assert finite==[((80,32,320),9)]
    assert check_rows(*large[0])==(Counter(),Counter())
    counts,obs=check_rows(*large[1])
    assert counts=={'rows':288,'positive directions':24}
    assert obs=={(0,3):12,(1,2):6,(-1,2):6}
    print('Large and finite spectra, labelled rows, obstructions:',large,finite,counts,obs)
if __name__=='__main__':check()
