"""Static columns of codegree a power of two. Integer Gram tests."""
from functools import cache
from itertools import product
from math import isqrt

from silvercolumns import retained, dot, v2


def column(f,b,t,V,W,pair,i,mode,partial):
    # On induction, try r S e_i or (r/2) V e_i.
    r=f[i-4]
    h=r//2 if mode else r
    p=b[i-4]//2 if mode else 1
    pg=(t[0],t[0],t[1],t[1])+t[2:]
    row=[p,p,0,0,None,None,None,None]
    for j,(u,y) in partial.items():
        a=(y if mode else u)[i]*r
        if a%f[j-4]:return
        row[j]=a//f[j-4]
    goal=h*h-2*p*p
    def values(k):
        if k<4:
            v=W
            scale=1 if mode else 1<<max(0,v2(r)-v//2)
        else:
            if f[k-4]%2:return (0,)
            v=2*v2(f[k-4])
            scale=1<<max(0,v2(r)-v//2)
            if k in pair and mode:scale=1
        top=h if k>3 else isqrt(max(0,goal//2))
        return [a for a in range(-top,top+1) if a%scale==0
                and (mode or a%2==int(v==V))]
    # Recover the entry of largest range by the sum.
    pp=[2]+[k for k in range(4,8) if row[k] is None]
    pv=sorted((len(values(k)),k,values(k)) for k in pp)
    _,last,lg=pv[-1]
    for vs in product(*(v[2] for v in pv[:-1])):
        for (_,k,_),u in zip(pv,vs):
            row[k]=u
            if k==2:row[3]=u
        s=sum(a for k,a in enumerate(row) if k!=last and (last!=2 or k!=3))
        if last==2 and (h-s)%2:continue
        v=(h-s)//(1+(last==2))
        if v not in lg:continue
        row[last]=v
        if last==2:row[3]=v
        cost=dot(row,row)
        if cost>(h*h if mode else (h*h+h*row[i])//2):continue
        if pair and row[pair[0]]!=row[pair[1]]:continue
        if any(sum(a for a,z in zip(row,pg) if z==k)!=h*int(k==pg[i]) for k in set(pg)):continue
        if not mode:
            if any((v*l)%r or (v%2!=int(2*v2(l)==V)) for v,l in zip(row[4:],f)):continue
            if any((v*l//r-row[i])%2 for v,l,z in zip(row[4:],f,pg[4:]) if z==pg[i]):continue
        yield tuple(row)


def trace_test(f,prev,r,u,T):
    # prev and (r,u) stand for integral vectors of character entries f_i u_i/r.
    # T consists of possible residues of Tr D, Tr H.
    for l,v in prev+[(r,u)]:
        n=l*r
        a=dot([j*k for j,k in zip(f,u[4:])],v[4:])
        d=u[0]*v[0]
        e=u[2]*v[2]
        T=tuple((x,y) for x,y in T if (x*d+y*e+a)%n==0)
        if not T:break
    return T


@cache
def lifts(V,W,h):
    def options(t):
        a=1<<(t//2+1+t%2)
        return (0,) if a>=h else range(a,h,2*a)
    return tuple(product(options(V),options(W)))


def psd(M):
    # Fraction-free Schur complements with positive pivots.
    while M:
        a=M[0][0]
        if a<0:return False
        if not a:
            if any(M[0]):return False
            M=[r[1:] for r in M[1:]]
        else:
            M=[[a*r[i]-r[0]*M[0][i] for i in range(1,len(M))] for r in M[1:]]
    return True


def forms(f,cols,finite=False):
    # Use the source vector f_i e_i for each column.
    ids=list(cols)
    n=len(ids)
    a=[cols[i][0] for i in ids]
    e=[tuple(2*z for z in cols[i][1]) for i in ids]
    S=[[f[i-4]*v[i] for v in a] for i in ids]
    T=[[f[i-4]*v[i] for v in e] for i in ids]
    N=[[int(i==j)*f[i-4]**2 for j in ids] for i in ids]
    rng=range(n)
    def form(x,y):
        return [[N[i][j]+x*S[i][j]+y*T[i][j] for j in rng] for i in rng]
    for v in (-2,2,4):
        if not psd(form(v,1)):return False
    G=form(2,1)
    # Multiply the second half of the Gram matrix by two in both indices.
    R=[[G[i][j]-4*dot(a[i],a[j]) for j in rng] for i in rng]
    C=[[4*(S[i][j]-dot(a[i],e[j])) for j in rng] for i in rng]
    B=[[4*(N[i][j]-dot(e[i],e[j])) for j in rng] for i in rng]
    if not psd([r+s for r,s in zip(R,C)]+[list(r)+s for r,s in zip(zip(*C),B)]):
        return False
    # Test if the column of differences belongs to the image of R.
    if not finite and not image(R,[v[0]-v[2] for v in a]):return False
    return True


def image(R,v):
    while R:
        a=R[0][0]
        if not a:
            if v[0]:return False
            R=[r[1:] for r in R[1:]]
            v=v[1:]
        else:
            v=[a*x-v[0]*r[0] for x,r in zip(v[1:],R[1:])]
            R=[[a*r[i]-r[0]*R[0][i] for i in range(1,len(R))] for r in R[1:]]
    return True


def complete(row,trace_lifts=lifts,finite=False):
    f,b,pair,disc,t,V,W,u,y=row
    pair=tuple(i+4 for i in pair)
    ids=[i for i in range(5,8) if i not in pair and f[i-4] in (8,16,32)]
    L=max([4]+[f[i-4] for i in ids])
    T=trace_test(f,[],4,u,trace_lifts(V,W,L*L))
    T=trace_test(f,[(4,u)],2,y,T)
    def extend(js,partial,prev,T):
        if not T:return
        if not js:
            yield partial.copy()
            return
        i=js[0]
        r=f[i-4]
        yy=list(column(f,b,t,V,W,pair,i,True,partial))
        for U in column(f,b,t,V,W,pair,i,False,partial):
            s=dot(U,U)
            valid=trace_test(f,prev,r,U,T)
            if not valid:continue
            for Y in yy:
                if s>r*r//4+r*(U[i]+Y[i])//2:continue
                if (r*U[i]//2-dot(U,Y))**2>(r*r-s)*(r*r//4-dot(Y,Y)):continue
                Z=trace_test(f,prev+[(r,U)],r//2,Y,valid)
                if not Z:continue
                partial[i]=U,Y
                if forms(f,partial,finite):
                    yield from extend(js[1:],partial,prev+[(r,U),(r//2,Y)],Z)
                del partial[i]
    yield from extend(ids,{4:(u,y)},[(4,u),(2,y)],T)


def result():
    for row in retained():
        for cols in complete(row):
            yield row,cols


def run():
    from collections import Counter
    records=list(result())
    counts=Counter((r[0],r[3],r[5],r[6]) for r,c in records)
    expected={(4,6,8,48):(0,2,2,14),(4,7,8,14):(0,1,2,6),
              (4,8,8,8):(0,2,2,2),(4,8,8,16):(0,2,2,6)}
    for (f,b,pair,disc,t,V,W,u,y),cols in records:
        assert expected[f]==b
        assert t[0]==t[2]
        if not pair:
            assert all(t[2+i]==t[2] for i,r in enumerate(f) if r%4==0)
        else:
            assert pair==(1,2) and t==(0,1,0,1,1,0)
    print("Power columns:",sorted(counts.items()))


if __name__=="__main__":
    run()
