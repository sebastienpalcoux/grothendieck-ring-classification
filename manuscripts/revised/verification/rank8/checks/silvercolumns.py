"""Two large pairs at discriminant eight. The rational four.
All square roots use outward rational enclosures in threefixed.refine.
"""
from fractions import Fraction as Q
from functools import cache
from itertools import product, combinations
from math import isqrt

from highpu import fundamental
from threefixed import dot, partitions, v2, single, static_data, refine


def heads():
    for g in range(6,12):
        for h in range(max(7,g),24):
            u=Q(3,4)-Q(1,g)-Q(1,h)
            if 2*(u-Q(1,h))>=1:continue
            yield g,h,u


@cache
def ratios(g,h):
    return [(a/g,b/h) for a,b in static_data((g,h))]


def cutoff():
    ans=[]
    for g,h,u in heads():
        if u>Q(1,2):continue
        for b,d in static_data((g,h)):
            v,r=b/g,d/h
            if 2*(v*v+r*r)>=1:continue
            gap=abs(1-v-r)+2*u-1
            ans.append((gap,g,h,b,d))
    assert min(ans)[0]==Q(1,30)


def squ(z):
    return isqrt(z)**2==z

def fields2(fs):
    yield None
    for f in sorted(set(fs)):
        if fs.count(f)<2:continue
        if fs.count(f)==3 and f in (7,9):yield (f,49 if f==7 else 81)
        for a in range(-f,f+1):
            if abs(a)>=3 and fundamental(a) and 2*f%abs(a)==0 and (a>0 or (f%a==0 and squ(f//(-a)))):
                yield f,a

def data(L=8192):
    for g,h,u in heads():
        for l in range(h,L+1):
            x=u-Q(1,l)
            if 2*x>=1:break
            fs=g,h,l
            for field in fields2(fs):
                v=g*h*l*(abs(field[1]) if field else 1)
                if not any(squ(z) for z in (v,2*v)):continue
                if not field and any(all((f+a)%(p*p) or i==j for i,a in enumerate(fs))
                        for p in (3,5) for j,f in enumerate(fs) if f%p==0 and f%(p*p)):continue
                if field and g==6 and all(a%3 for a in (h,l)):continue
                # A large last label can change the head inequality
                # by at most 2/l + sqrt(8/l). Avoid long loops there.
                if l>h:
                    if not any(2*(z*z+r*r)<1 and
                           max(abs(1-z-r)+2*x-1,0)**2*l<=8
                           for z,r in ratios(g,h)):continue
                for vs in static_data(fs):
                    z=[t/f for t,f in zip(vs,fs)]
                    q=1-sum(z)
                    if abs(q)+2*x>1:continue
                    if q*q/2+2*sum(i*i for i in z)>1 or 2*sum(i*i for i in z)>=1:continue
                    if q*q/x+sum(i*t for i,t in zip(z,vs))>8:continue
                    yield fs,field,tuple(int(v) if v.denominator==1 else v for v in vs)


def splitrows(fs,field,means):
    # In the lists after data(), all possible non-rational
    # orbits have size two. For even labels two does not split.
    assert field is None or field[1] in (-7,5,-3,8,-8,12)
    j=fs.index(field[0]) if field else -1
    agg=[(1,single(f)) for f in fs]
    if j>=0:
        r=fs[j]
        agg[j:j+2]=[(2,tuple(range(-isqrt(4*r),isqrt(4*r)+1)))]
    for t in product(*(v for m,v in agg)):
        bs=tuple(a for (m,v),a in zip(agg,t) for _ in range(m))
        if any(bs[i]>bs[i+1] and fs[i]==fs[i+1] for i in range(2) if not field):continue
        if any(sum(v for f,v in zip(fs,bs) if f==l)!=means[k]*fs.count(l)
               for k,l in enumerate(fs)):continue
        xs=tuple(Q(a,f) for f,a in zip(fs,bs))
        x=1-sum(Q(1,f) for f in (4,)+fs)
        q=1-sum(xs)
        if 2*dot(xs,xs)>=1 or q*q/2+2*dot(xs,xs)>1 or q*q/x+dot(xs,bs)>8:continue
        yield (4,)+fs,(0,)+bs,() if j<0 else (j+1,j+2),field[1] if field else 1


def blocks(f,b,pair,disc):
    # D,H,4,... collapsed pairs
    for t in partitions(6,-1):
        D,H,A,*_=t
        y=t[2:]
        if pair and y[pair[0]]!=y[pair[1]]:continue
        if pair and f[pair[0]]==8 and y[pair[0]]==A:continue
        if any((t.count(k)!=1+(i in pair)) if r%2 else t.count(k)<2
                for i,(k,r) in enumerate(zip(y,f))):continue
        if any(i<j and i not in pair and j not in pair and y[i]==y[j] and
               (f[i]+f[j]-2*(b[i]-b[j]))%8 for i in range(4) for j in range(4)):continue
        if any(v2(a)==1 and i not in pair and
              t.count(y[i])!=2+bool(pair and y[pair[0]]==y[i])
              for i,a in enumerate(f)):continue
        if any(sum(Q(1,r) for r,k in zip(f,y) if k==l).denominator%2==0 or
               sum(Q(v-1,r) for r,v,k in zip(f,b,y) if k==l)
               for l in set(y)-{D,H}):continue
        yield t


def vals(f,pair,disc,t):
    # Twice the valuations. At v2(k) >= 2a, both trace residues are zero.
    D,H=t[:2]
    y=t[2:]
    a=max(map(v2,f))
    def k(i):return v2(sum((Q(1,r) for r,l in zip(f,y) if l==i),Q(0)).denominator)+1
    m,n=k(D),k(H)
    if D!=H: ks=[(m,n)]
    else: ks=[(m,j) for j in range(1,m)]+[(i,i) for i in range(m+1,max(m+2,2*a+1))]
    for (i,j),r,s in product(ks,(0,1),(0,1)):
        if not r and i<2 or not s and j<2:continue
        V,W=2*i+r,2*j+s
        if V<2*a or V<W:continue
        if W==3 and t.count(H)>1:continue
        if any((sum(v2(e) for e,z in zip(f,y) if z==k)+(V-3)*(D==k)+(W-3)*(H==k)
              -v2(abs(disc))*bool(pair and y[pair[0]]==k))%2 for k in set(t)):continue
        if any(v2(r0)==1 and p not in pair and
               ((l==D and V!=4) or (l==H and W!=4))
               for p,(r0,l) in enumerate(zip(f,y))):continue
        yield V,W


@cache
def columns(f,pair,t,V,W,finite=False):
    D,H,A,*_=t
    h=(D,D,H,H)+t[2:]
    def sums(U,goal):
        if pair and U[4+pair[0]]!=U[4+pair[1]]:return False
        return all(sum(a for a,b in zip(U,h) if b==k)==goal*int(k==A) for k in set(t))
    ys=[]
    def adds(Y):
        if Y[2]!=Y[3] or not sums(Y,2):return
        if any(r%4 and a for r,a in zip(f,Y[4:])):return
        if not finite and dot(Y,Y)==4 and (Y[2] or sum(Q(v,r) for v,r in zip(Y[4:],f))!=Q(1,2)):return
        ys.append(Y)
    for i in range(4,8):adds(tuple(2*int(j==i) for j in range(8)))
    for i,j in combinations(range(2,8),2):adds(tuple(int(a in (i,j)) for a in range(8)))
    for i in range(2,8):
        for z in combinations([a for a in range(2,8) if a!=i],3):
            adds(tuple(int(k in z)-int(k==i) for k in range(8)))
    if not ys:return []
    def entry(r):
        if r%2:return (0,)
        if 2*v2(r)==V:return (-3,-1,1,3)
        return (-2,0,2)
    out=[]
    for a,*u in product((-1,1) if V==W else (-2,0,2),*map(entry,f)):
        U=(1,1,a,a)+tuple(u)
        l=u[0]
        R=dot(U,U)
        if R>8+2*l or not sums(U,4):continue
        if any(r*i%4 or (b==A and (r*i//4-l)%2) for r,i,b in zip(f,u,t[2:])):continue
        if not finite and R==8+2*l and (a!=1 or 1-sum(Q(1-v,r) for r,v in zip(f,u))!=Q(1,2)):continue
        for Y in ys:
            j=Y[4]
            if R>4+2*l+2*j or 2+j<=abs(l):continue
            if (2*l-dot(U,Y))**2>(16-R)*(4-dot(Y,Y)):continue
            if R==8+2*l and j!=2:continue
            out.append((U,Y))
    return out


def small():
    cutoff()
    known=set()
    for fs,field,means in data():
        for f,b,pair,disc in splitrows(fs,field,means):
            for t in blocks(f,b,pair,disc):
                for V,W in vals(f,pair,disc,t):
                    for U,Y in columns(f,pair,t,V,W):
                        if refine(8,f[1],f[2],pair,b,t,U,Y,last=f[3]):
                            item=f,b,pair,disc,t,V,W,U,Y
                            if item not in known:
                                known.add(item)
                                yield item


def retained():
    for f,b,pair,disc,t,V,W,U,Y in small():
        if f[1]==6:
            if disc!=1:
                assert f==(4,6,12,12) and pair==(2,3)
                continue
            if any((b[1]-a)%3 for r,a in zip(f,b) if r%9==3):
                assert sum(r%9==3 for r in f)==1
                continue
        if f[1]==10:
            assert f==(4,10,10,10) and disc==5
            continue
        if pair:
            if 12 in f:
                assert disc==8 and t[2]==t[2+pair[0]]
                continue
            assert disc in (-8,8) and f[pair[0]]==8
            if b[pair[0]]%2:continue
        yield f,b,pair,disc,t,V,W,U,Y


def run():
    from collections import Counter
    print("Discriminant eight before the auxiliary columns:",
          sorted(Counter(f for f,*_ in retained()).items()))


if __name__=="__main__":
    run()
