"""Dyadic blocks and congruences for four rational codegrees.
The order on induction is P, P', H, H', followed by sorted static labels.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import isqrt
from goldstatic import records,scalar
from threefixed import single,v2
from threefixed import partitions,dot,refine
from itertools import combinations
from silverpower import forms,complete


def split(fs,field,b,test=scalar):
    t=0
    pairs=[]
    A=[]
    if len(field)<=2:return
    for f,h,d in field:
        if h>1:pairs.append(tuple(range(t,t+h)))
        if h==1:
            A.append(single(f) if fs.count(f)>1 else (int(b[t]),))
        elif h==2 and not f%2:
            if d%4==0 and f%4==0:A.append(tuple(v for v in range(-isqrt(4*f),isqrt(4*f)+1,2)))
            else:A.append(tuple(range(-isqrt(4*f),isqrt(4*f)+1)))
        else:A.append((1,))
        t+=h
    pair=pairs[0] if pairs else ()
    disc=next((d for f,h,d in field if h>1),1)
    assert disc in (1,-7,8,-8,5,-3,12,-4,24,-24,28)
    for z in product(*A):
        if any(r==s and u>v for r,s,u,v in zip(field,field[1:],z,z[1:])):continue
        bs=tuple(a for a,(_,h,_) in zip(z,field) for _ in range(h))
        if any(sum(e for i,e in zip(fs,bs) if i==f)!=fs.count(f)*c for f,c in zip(fs,b)):continue
        if not test(fs,bs):continue
        yield fs,bs,pair,disc


def pre(fs,b,pair,d):
    # single totally ramified partner for rational axes including 3,7
    for p in (3,7):
        for i,f in enumerate(fs):
            if i in pair or f%p or not f%(p*p): continue
            options=[]
            for j,g in enumerate(fs):
                if i==j or g%p or not g%(p*p):continue
                if j in pair and pow(d,(p-1)//2,p)==p-1:continue
                r=2 if j in pair and not d%p else 1
                if (r*f+g)%(p*p):continue
                if j not in pair and (b[i]-b[j])%p:continue
                options.append(j)
            if not options:return False
    if d==-7 and fs[pair[0]]==7:
        assert all((2*f+7)%49 for i,f in enumerate(fs) if i not in pair)
        return False
    return True


def blocks(f,b,pair,disc):
    # D,H,4,... collapsed pairs
    for t in partitions(6,-1):
        D,H=t[:2]
        y=t[2:]
        if pair and y[pair[0]]!=y[pair[1]]:continue
        if pair and f[0]==4 and f[pair[0]]==8 and y[pair[0]]==y[0]:continue
        if any((t.count(k)!=1+(i in pair)) if r%2 else t.count(k)<2
                for i,(k,r) in enumerate(zip(y,f))):continue
        if any(i<j and i not in pair and j not in pair and y[i]==y[j] and
               (f[i]+f[j]-2*(b[i]-b[j]))%8 for i in range(4) for j in range(4)):continue
        if any(v2(a)==1 and i not in pair and (y[i] in (D,H) or
              t.count(y[i])!=2+bool(pair and y[pair[0]]==y[i]))
              for i,a in enumerate(f)):continue
        if any(sum(Q(1,r) for r,k in zip(f,y) if k==l).denominator%2==0 or
               sum(Q(v-1,r) for r,v,k in zip(f,b,y) if k==l)
               for l in set(y)-{D,H}):continue
        if any((sum(v2(e) for e,z in zip(f,y) if z==k)
              -v2(abs(disc))*bool(pair and y[pair[0]]==k))%2 for k in set(t)):continue
        yield t


def vals(f,pair,disc,t):
    D,H=t[:2]
    y=t[2:]
    a=max(map(v2,f))
    def k(i):return v2(sum((Q(1,r) for r,l in zip(f,y) if l==i),Q(0)).denominator)+1
    m,n=k(D),k(H)
    if D!=H: ks=product((m,),range(0 if n==1 else n,n+1))
    else: ks=[(m,j) for j in range(m)]+[(i,i) for i in range(m if m==1 else m+1,max(m+2,2*a+1))]
    for V,W in ks:
        if V<a or V<W:continue
        if not W and t.count(H)>1:continue
        yield V,W


@cache
def cols(f,b4,pair,t,V,W,finite=False):
    D,H,A,*_=t
    h=(D,D,H,H)+t[2:]
    def sums(U,goal):
        if pair and U[4+pair[0]]!=U[4+pair[1]]:return False
        return all(sum(a for a,b in zip(U,h) if b==k)==goal*int(k==A) for k in set(t))
    ys=[]
    def adds(Y):
        if Y[0]!=b4//2 or Y[0]!=Y[1] or Y[2]!=Y[3] or not sums(Y,2):return
        if any(r%4 and a for r,a in zip(f,Y[4:])):return
        if not finite and dot(Y,Y)==4 and (Y[0]!=Y[2] or
              Y[0]*(1-sum(Q(1,r) for r in f))+sum(Q(v,r) for v,r in zip(Y[4:],f))!=Q(1,2)):return
        ys.append(Y)
    for i in range(4,8):adds(tuple(2*int(j==i) for j in range(8)))
    for i,j in combinations(range(8),2):adds(tuple(int(a in (i,j)) for a in range(8)))
    for i in range(8):
        for z in combinations([a for a in range(8) if a!=i],3):
            adds(tuple(int(k in z)-int(k==i) for k in range(8)))
    if not ys:return []
    def entry(r):
        if r%2:return (0,)
        if v2(r)==V:return (-3,-1,1,3)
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
            if R>4+2*l+2*j or 2+j<abs(l):continue
            if (2*l-dot(U,Y))**2>(16-R)*(4-dot(Y,Y)):continue
            if R==8+2*l and j!=2:continue
            if not W and (U[2] or Y[2]):continue
            if not forms(f,{4:(U,Y)},finite):continue
            out.append((U,Y))
    return out


def data(v,test=scalar,finite=False,loss=0,energy=0):
    stat=[Counter() for i in range(5)]
    for r in v:
        for f,b,pair,d in split(*r,test=test):
            k=(f, d)
            stat[0][k]+=1
            if not pre(f,b,pair,d):continue
            stat[1][k]+=1
            for t in blocks(f,b,pair,d):
                assert t[0] in t[2:] or t[1] in t[2:]
                stat[2][k]+=1
                for V,W in vals(f,pair,d,t):
                    stat[3][k]+=1
                    if f[0]!=4:
                        yield f,b,pair,d,t,V,W,None,None
                        continue
                    for U,Y in cols(f,b[0],pair,t,V,W,finite):
                        if not refine(5,f[1],f[2],pair,b,t,U,Y,last=f[3],loss=loss,energy=energy):continue
                        stat[4][k]+=1
                        yield f,b,pair,d,t,V,W,U,Y
    print("Dyadic stages (lists with fields, records):",[(len(s),sum(s.values()))for s in stat])


@cache
def traces(V,W,h):
    # Arguments are doubled valuations in silverpower.complete.
    def options(i):
        if i==0:return (0,)  # H odd, all its column entries vanish
        a=2**(i//2+1)
        return (0,) if a>=h else range(a,h,2*a)
    return tuple(product(options(V),options(W)))


def tens(row):
    f,b,p,d,t,V,W,U,Y=row
    assert p and f[p[0]]==10
    if W!=1 or t[1]!=t[p[0]+2] or t.count(t[1])!=3:return
    a=b[p[0]]
    if a%2:return
    x=1-sum(Q(1,i) for i in f)
    q=1-sum(Q(u,i) for u,i in zip(b,f))
    w=Q(a-1,10)
    e=-w
    s=x-w
    u=q-e
    assert (u*u+e*e+2*sum(Q(r,i)**2 for r,i in zip(b,f))>1 or
            any(5*((h*s+u)**2+(h*w+e)**2)>c*c for h,c in ((0,1),(4,3))))


def last(rows):
    for row in rows:
        f,b,p,d,t,V,W,U,Y=row
        assert f[0]==4
        if p:
            if d==5:
                tens(row)
            elif d==-3:
                assert f[p[0]]==12 and b[p[0]]%2
            else:
                assert d==8 and f[p[0]]==12 and t[2+p[0]]==t[2]
            continue
        for cols0 in complete((f,b,p,d,t,2*V,2*W,U,Y),traces):
            yield row,cols0


def projection(f,b):
    # The contribution of the extra pair is zero for rational entries.
    # Use the larger of the two possible rational enclosures on the right.
    x=1-sum(Q(1,i) for i in f)
    q=1-sum(Q(a,i) for a,i in zip(b,f))
    from golden import root
    bound=(root(Q(1,5)-q*q/2)+root(Q(9,5)-(4*x+q)**2/2))**2
    assert 8*(Q(3,4)-x)**2>bound
    assert Q(8,3)*(1-x)**2>bound


def run():
    rows=list(data(records()))
    print("After the four-column:",len(rows))
    print("Nonrational orbits at this stage:",
          sorted({(f[p[0]],d) for f,b,p,d,*_ in rows if p}))
    out=list(last(rows))
    print("After the auxiliary columns:",
          sorted(Counter(r[0] for r,c in out).items()))
    for (f,b,p,d,t,V,W,U,Y),columns in out:
        if f[1]==9:
            assert f in ((4,9,9,9),(4,9,9,16))
            assert U==(1,1,0,0,2,0,0,0)
            assert Y==(1,1,0,0,0,0,0,0)
            assert V>=3
            projection(f,b)
        else:
            assert f==(4,8,8,16) and b==(0,2,2,6)
            assert len(set(t))==1 and V==5
            assert any(u[2]==y[2]==0 and u[7]==2 and y[7]==0 and y[0]==1
                       for u,y in (columns[5],columns[6]))
    projection((4,9,9,9),(2,1,1,1))  # also covers a cubic orbit


if __name__=="__main__":
    run()
