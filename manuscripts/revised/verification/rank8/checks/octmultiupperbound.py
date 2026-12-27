"""Exact dual certificates for the two remaining profiles at q=32."""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
from pathlib import Path

SCALE = 10**8
EPS = Q(1, 10**8)
ROOT = 10**20
COND = (1,12,8,24,5,60,40,120)
INTERVALS = (944,1100,1200,1300,1360,1400,1429)
PROFILES = {9: (16,0,12,4,8,8,16,0,8,8,8,0,0,-8,-5,14,15),
            11:(16,0,16,0,8,8,16,0,8,8,4,4,0,-8,-7,16,16)}


def root(x):
    return Q(isqrt(int(x*ROOT**2)),ROOT)


def upper_energy(z):
    return 7-30*z-12*root(z*(1-6*z))


def signed_root(v,d):
    return v*(root(d)+(Q(1,ROOT) if v<0 else 0))


def sign(i,g):
    return (-1)**bin(i&g).count('1')


def modes(profile):
    p=tuple(Q(t,16) for t in PROFILES[profile])
    x,y,r,v,t=p[12:]
    assert 2*t-v==1 and not x and y==Q(-1,2)
    for i,m in enumerate((1,5,2,6,3,7,4)):
        if m!=4:
            a,b=p[2*i:2*i+2]
        if m&1:
            yield m,a,[(s,0,0,0,0) for s in (-1,1)]+[(0,0,Q(3*s,2),0,0) for s in (-1,1)]
            yield m,b,[(0,2*s,0,0,0) for s in (-1,1)]
            continue
        if m==4:
            pairs=(((t+2*r)/3,1,-1),(2*(t-r)/3,Q(-1,2),-1),(t-v,0,1))
        else:
            e,f=(x,y) if m==2 else (0,0)
            pairs=[((a+s*e)/2,s,0) for s in (1,-1)]+[
                   ((b+s*f)/2,0,2*s) for s in (1,-1)]
        for c,p0,y0 in pairs:
            yield m,c,[(u*j*p0,u*j*y0,u*k*p0*(1 if m==6 else -1),
                        1-j if m==2 else 0,1 if p0 else -1)
                       for j,k in ((1,1),(Q(-1,3),1),(0,Q(-1,2)))
                       for u in (1,Q(-1,5) if m==2 else -1)]


def extra(profile,tag,m,p,y,z,h,side):
    # Return rational and radical coefficients for the extra lower bound.
    if tag==1:
        return (h if profile==9 else h*side),0
    if tag==2 and m==2:
        return -y,0
    if tag==3:
        if profile==9 and m==3:return -y,0
        if profile==11:
            if m in (2,3):return -y,0
            if m==7:return -Q(y,2),0
    if tag in (4,5) and m==2:
        return 0,p*(1 if tag==5 else -1)
    if tag==6 and m==3:
        return 0,-p
    return 0,0


CONSTANTS={9:(0,-3000,-9730,-9570,-1090,1190),
           11:(0,0,-9550,-21939,-1080,1190,-890)}


class Row:
    def __init__(self,line):
        d,t,tag,*v=map(int,line.split())
        assert d in PROFILES and 0<=t<len(INTERVALS)-1
        assert 0<=tag<len(CONSTANTS[d]) and len(v)==28
        assert max(map(abs,v))<=100000*SCALE
        self.d,self.t,self.tag=d,t,tag
        p=tuple(Q(a,SCALE) for a in v)
        x,y,w,h,e,self.mu,self.nu=p[:7]
        R=p[7:14]
        L=self.L=(0,)+p[14:21]
        A=(0,)+p[21:28]
        assert 0<=h<=1 and e>=0 and self.nu>=0 and min(L)>=0
        assert not self.nu or L[3]>0
        assert tag or not e
        if tag:
            assert not self.mu and not self.nu and not any(L)
        val=x+y+w+h*sum(2*r-r*r for r in R)
        val+=e*Q(CONSTANTS[d][tag],10000)
        val-=sum(c*q*q for c,q in zip(L,A))+L[2]/36
        if self.nu:val-=self.nu**2/(4*L[3])
        for m,b,ys in modes(d):
            if not b:continue
            assert b>0
            D=COND[m]
            a=x-h*sum(sign(m,g)*r*r for g,r in enumerate(R,1))
            f=y+h*sum(sign(m,g)*2*r for g,r in enumerate(R,1))
            a+=2*L[m]*A[m]
            if m==2:a+=self.mu
            if m==3:a-=self.nu
            costs=[]
            for p0,y0,z0,j,s in ys:
                l,r=extra(d,tag,m,p0,y0,z0,j,s)
                cost=signed_root(a*p0+f*y0+w*z0+e*r,D)/D+e*l
                if m!=2:cost-=L[m]*Q(p0)**2/D
                costs.append(cost)
            val+=b*min(costs)
        low,high=INTERVALS[t:t+2]
        v=max(h*upper_energy(z)+w*z for z in (Q(low,10000),min(Q(high,10000),Q(1,7))))
        self.gap=val-8*v

    @lru_cache(None)
    def term(self,s,u,x,i,b,v,k):
        L=self.L
        assert s in (1,2,4,8) and u in (1,2) and s*u*u<=8
        assert b in (-1,0,1) and 0<=v<=2 and -64<=x<=64
        assert i in (-1,1,2,3,4,5,6,7)
        assert k in (0,1,2,3,4,5,6) and (i==2 or not k)
        f=Q(x,384)*root(2)
        c=Q(0)
        lo,hi=-1,1
        if i==2:
            assert b
            if k in (3,4,5):c=L[k]*Q(94868 if k==4 else 86602 if k==3 else 91287,100000)**2
            a={1:Q(118,1000),2:Q(35356,100000),6:Q(71,1000)}.get(k,1)
            lo,hi=(0,a) if b>0 else (-a,0)
        elif i==-1:
            if L[4]+L[6]:c=L[4]*L[6]/(L[4]+L[6])
        else:
            c=L[i]
        q=self.nu*v if i==3 else 0
        def val(a):
            y=max(abs(a),q/(2*c)) if q else abs(a)
            return L[2]*(a-f)**2-self.mu*u*a+c*y*y-q*y+(q*q/(4*c) if q else 0)
        pts=[Q(lo),Q(hi),Q(0)]
        if c+L[2]:
            for j in (-1,1):
                pts.append((self.mu*u+2*L[2]*f+j*q)/(2*(L[2]+c)))
        if q:
            pts.extend((q/(2*c),-q/(2*c)))
            if L[2]:pts.append(self.mu*u/(2*L[2])+f)
        return Q(s,8)*min(val(a) for a in pts if lo<=a<=hi)

from itertools import product
from collections import Counter


def cases(z):
    for i in range(8):
        if z[-1]>>i&1:
            for b in ((-1,1) if i in (0,2) else (0,)):
                yield (i or -1),b


def options(z,c,t,h):
    s,u,n,m,v,x,g=z
    i,b=c
    cap=[0]
    if i==2:
        if s==1:
            cap=[1 if any(y[0]==2 and j[0] in (4,5) for y,j in zip(t,h)) else 2]
        if s==2:
            k=(m-4).bit_length()-1
            assert m==4+(1<<k) and k in (3,4,5)
            if k==3:assert not v
            cap=[k]
            if n==10:cap.append(1 if k==3 else 6)
    return [(s,u,x,i,b,v if i==3 else 0,k) for k in cap]


def balanced(t,h):
    weights=Counter()
    total=0
    for z,c in zip(t,h):
        s,u,n,m,v,x,g=z
        i,b=c
        if not b:continue
        w=s*u*b//(2 if i==-1 else 1)
        total+=w
        weights[z,c,w]+=1
    if not total:return True
    return any(total==sum(2*q*w for q,(z,c,w) in zip(counts,weights))
               for counts in product(*(range(1+n//2) for n in weights.values())))


REPEATED_ELEVEN = ((14,8),(14,12),(60,8),(204,10))


def variants(d,t):
    assert d in PROFILES
    assert sum(s*u*u for s,u,*_ in t)==8
    assert all(g>0 for *_,g in t)
    if d==9 and any(s==2 and m==12 and v==2 for s,u,n,m,v,x,g in t):return
    if d==11 and len(t)==2 and t[0][0]==4:
        assert all(s==4 and v==1 and u==1 for s,u,n,m,v,x,g in t)
    for h in product(*(cases(z) for z in t)):
        if len(t)==1 and t[0][0]==2 and h[0][0]==2:
            s,u,n,m,v,x,g=t[0]
            if d==11 or not (n in (8,12) and m in (20,36)):
                if n!=10 and (n,m)!=(14,68):
                    assert n in (8,12) and m in (20,36)
                continue
        elif not balanced(t,h):
            continue
        if len(t)==2 and t[0][0]==4:
            if d==11 and sum(i==3 for i,b in h)==1:continue
            if h[0]==h[1] and h[0][0]==2:
                assert t[0]==t[1]
                _,_,n,m,_,_,_=t[0]
                if d==11:assert (m,n) in REPEATED_ELEVEN
                if m==14:assert n in (8,12)
                continue
        for y in product(*(options(z,c,t,h) for z,c in zip(t,h))):
            if sorted((z[0],z[2],z[3],w[3],w[6]) for z,w in zip(t,y))==[
                   (2,10,12,2,1),(2,10,12,2,1),(2,10,20,4,0),(2,10,36,5,0)]:
                continue
            yield tuple(sorted(y))


def read_plan(f):
    for k in range(int(next(f))):
        d,n,*p=map(int,next(f).split())
        assert len(p)==7*n and n
        yield d,tuple(tuple(p[i:i+7]) for i in range(0,len(p),7))


def verify():
    path=Path(__file__).with_name('octmultiupperangle.txt')
    with path.open() as f:
        rows=[Row(next(f)) for _ in range(int(next(f)))]
        plan=list(read_plan(f))
        assert not f.read().strip()
    # Identical size-four records admitting the signature with index two.
    repeated = [(d,t[0]) for d,t in plan if len(t)==2 and t[0]==t[1]
                and t[0][0]==4 and t[0][6]&4]
    assert Counter(d for d,r in repeated)=={9:16,11:4}
    assert tuple(sorted((r[3],r[2]) for d,r in repeated if d==11))==REPEATED_ELEVEN
    assert all(r[2] in (8,10,12) for d,r in repeated)
    for k in PROFILES:
        patterns={v for d,t in plan if d==k for v in variants(k,t)}
        for j in range(len(INTERVALS)-1):
            xs=[r for r in rows if r.d==k and r.t==j]
            if j not in (1,2):
                assert any(not (r.tag or r.mu or r.nu or any(r.L))
                           and r.gap>EPS for r in xs)
                continue
            for tag in range(1,len(CONSTANTS[k])):
                assert any(r.tag==tag and r.gap>EPS for r in xs)
            for z in patterns:
                assert any(not r.tag and r.gap+sum(r.term(*a) for a in z)>EPS
                           for r in xs),(k,j,z)
        print('Profile',k,'angular patterns',len(patterns))
    print('Supports',len(plan),'rational certificates',len(rows))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    verify()
