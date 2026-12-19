"""The last four rational codegrees at discriminant five.
The scalar filtration keeps the mean on each group of equal positions.
The check of rational partners uses inert primes only.
"""
from fractions import Fraction as Q
from itertools import product
from math import isqrt
from functools import cache
from math import prod
from highpu import fundamental
from golden import root,LIMITS
from threefixed import static_data,single


def small():
    for f in range(4,10):
        if f==5:continue
        for g in range(max(6,f),19):
            for h in range(g,121):
                fs=(f,g,h)
                x0=1-sum(Q(1,i) for i in fs)
                if x0-Q(1,h)>Q(579,1000):break
                yield fs,x0


def head(cap):
    d={}
    for fs,x in small():
        if x-Q(1,cap)>Q(579,1000):continue
        for b in static_data(fs):
            q=1-sum(j/i for j,i in zip(b,fs))
            if 2*sum((j/i)**2 for j,i in zip(b,fs))>=1:continue
            if 4*x+q>3*root(Q(2,5))+Q(4,cap)+root(Q(8,cap)):continue
            d.setdefault(fs,[]).append(b)
    return d


def scalar(fs,b):
    x=1-sum(Q(1,i) for i in fs)
    z=[Q(j,i) for j,i in zip(b,fs)]
    q=1-sum(z)
    vv=2*sum(k*k for k in z)
    if vv>=1 or q*q/2+vv>1:return False
    if q*q/x+sum(v*c for v,c in zip(b,z))>8:return False
    return all(5*(a*x+q)**2<=2*C*C for a,C in LIMITS)


def sq(i):return isqrt(i)**2==i


@cache
def orbits(f,m):
    if m==0: return [()]
    d=[(1,1)]
    if m>=2:
        d+=[(2,i) for i in range(-f,f+1) if abs(i)>=3 and fundamental(i) and 2*f%i==0 and (i>0 or f%i==0)]
    if m>=3 and f in (7,9): d.append((3,f**2))
    if m==4:d.append((4,1))  # placeholder for the all-equal case
    return [((f,h,a),)+tail for h,a in d for tail in orbits(f,m-h) if not tail or (f,h,a)<=tail[0]]


def fields(fs):
    for v in product(*(orbits(f,fs.count(f)) for f in sorted(set(fs)))):
        field=sum(v,())
        im=[f//abs(d) for f,h,d in field if d<0]
        if len(im)==1 and not sq(im[0]):continue
        p=prod(fs)*prod(abs(d) for f,h,d in field)
        if not (sq(p) or sq(5*p)):continue
        # all rational, singleton at inert primes
        if len(field)==4:
            if any(all(i==j or (h+k)%(p*p) for j,h in enumerate(fs))
                 for p in (3,7,13,17,23) for i,k in enumerate(fs) if not k%p and k%(p*p)):continue
        yield field


def records():
    for base,x in small():
        f,g,h=base
        if x-Q(1,h)>Q(579,1000):continue
        poss=[b for b in static_data(base) if 2*sum((j/i)**2 for j,i in zip(b,base))<1]
        lim=min((4*x+1-sum(j/i for j,i in zip(b,base)) for b in poss),default=10)
        for l in range(h,1025):
            if x-Q(1,l)>Q(579,1000):break
            if l>h and lim>3*root(Q(2,5))+Q(4,l)+root(Q(8,l)):break
            fs=base+(l,)
            fl=list(fields(fs))
            if not fl:continue
            if l==h:bs=static_data(fs)
            else:bs=(b+(j,) for b in poss for j in single(l))
            for b in bs:
                if not scalar(fs,b):continue
                for field in fl:yield fs,field,tuple(map(Q,b))


def cutoff():
    heads=head(1024)
    assert sum(map(len,heads.values()))==13
    for fs,vals in heads.items():
        assert fs[0]==4
        if fs==(4,6,6):continue
        assert len(set(fs))==3
        for b in vals:
            exc=sum(Q(t-1,f) for t,f in zip(b,fs) if f%4==2)
            assert abs(exc)>=Q(1,6)
    # A triple on the last three positions. A triple on the
    # first three positions has codegree at most nine.
    values=set()
    for f in range(4,10):
        if f==5:continue
        for g in range(max(6,f),121):
            fs=(f,g,g,g)
            if 1-Q(1,f)-Q(3,g)>Q(579,1000):break
            if any(scalar(fs,b) for b in static_data(fs)):values.add(g)
    assert values=={6,7,8,9,10,12}
    print("Possible initial triples above 1024:",sorted(heads))


def run():
    cutoff()
    rows=list(records())
    print("Static lists with means and fields:",len(rows),len({r[0] for r in rows}))
    special={fs for fs,field,b in rows if len(field)<3}
    assert special=={(6,6,6,6),(8,8,8,8),(4,9,9,9),(6,6,9,9),
                     (6,6,12,12),(6,6,18,18)}
    print("Special lists with one or two static orbits:",sorted(special))
    for fs,field,b in rows:
        if len(field)>2:continue
        if fs==(4,9,9,9):
            assert field[-1]==(9,3,81) and b[0]==2
        elif fs[0]==6 and fs[-1]!=6:
            assert all(d==-3 for f,h,d in field)
        elif fs[0]==8:
            assert b[0]==Q(5,2)
            assert all(h==4 or (h==2 and d in (-4,8,-8)) for f,h,d in field)


if __name__=="__main__":
    run()
