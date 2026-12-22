"""Exact angular costs for the common lists at (2,7), Y120=0."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import groupby, product
from math import isqrt
import os
from pathlib import Path
from subprocess import PIPE, run as execute
from tempfile import TemporaryDirectory

import octmultipairshapes
import octmultipairtrace
import octmultipairweights
import octmultisplit

SOURCE = Path(__file__).resolve().with_suffix(".cc")


def cohort(i):
    """Return size, t2, t7, n/4."""
    if i in (1,2):
        return 2,2,0,i
    if i in (5,6):
        return 2,0,2,i-4
    if i in (17,21):
        return 4,0,2,1+(i==21)
    if i in (19,24):
        return 4,2,0,1+(i==24)
    if i == 18:
        return 4,1,1,1
    if i in (20,26,29):
        return 4,2,2,1+(i!=20)+(i==29)
    assert i==39
    return 8,1,1,1


def classes(data,shapes,allowed):
    seen,visited = set(),set()
    for line in data.splitlines():
        e,j,n,*values = line.split()
        u = shapes[int(j)]
        assert (e,u) not in visited and int(n)==len(values)
        visited.add((e,u))
        for value in values:
            sig = tuple(int(c,16) for c in value)
            assert len(sig)==len(u) and all(1<=k%8<=7 for k in sig)
            seen.add((u,sig))
    assert visited==set(product(("0","1"),allowed))
    return seen


def options(i,z,d,axis):
    s,a,b,n = cohort(i)
    h = (z>>3)^d
    if n>1 or s==2:
        if h:
            return ()
        if s==2 and n==1 and (a,b)[axis]:
            return 0,-2,2
        return (0,)
    if h:
        return -1,1
    if not (a,b)[axis]:
        return 0,-2,2
    return (0,)


def select(u,sig,d,axis):
    for x in product(*(options(i,z,d,axis) for i,z in zip(u,sig))):
        if sum(cohort(i)[0]*k*k for i,k in zip(u,x))>16:
            continue
        if not sum(cohort(i)[0]*cohort(i)[1+axis]*k for i,k in zip(u,x)):
            yield x


def groups(rows):
    for u,sig in rows:
        for d in (0,1):
            if not any(select(u,sig,d,1)):
                continue
            for x in select(u,sig,d,0):
                yield tuple(sorted((i,k&7,h) for i,k,h in zip(u,sig,x))),d


def check(q,k):
    totals = {0}
    for (i,b,h,e),copies in groupby(q):
        if b!=k:
            continue
        n = len(list(copies))
        s,a,r,_ = cohort(i)
        v = (a if k==2 else r)*s
        if v:
            stop = -n-1 if a==r==2 else -1
            totals = {x+y*e*v for x in totals for y in range(n,stop,-2)}
    return 0 in totals


def orientations(g):
    signs = []
    for key,copies in groupby(g):
        i,k,h = key
        n = len(list(copies))
        _,a,b,_ = cohort(i)
        if (k==2 and a) or (k==7 and b):
            signs.append([[(*key,-1)]*j+[(*key,1)]*(n-j) for j in range(n+1)])
        else:
            signs.append([[(*key,0)]*n])
    for w in product(*signs):
        q = tuple(sum(w,[]))
        if check(q,2) and check(q,7):
            yield q


def root(d):
    return Q(isqrt(10**30*d),10**15)


C, D = 3*root(8)/32, root(120)/16
W = {i:root(d)/16 for i,d in ((3,24),(5,60),(6,40))}


@lru_cache(None)
def cost(i,k,h,e,l,r):
    """Minimum contribution to the rationally rounded weighted sum."""
    s,a,b,_ = cohort(i)
    x,y = (h-a)/(6*root(8)), -b/(4*root(120))
    X,Y = x-l*a/(2*C), y-r*b/(2*D)
    p = C*(X-x)**2 + D*(Y-y)**2
    u,v = abs(X),abs(Y)
    if k in (1,4):
        val = 0
    elif k in (2,7):
        if e:
            if k==2:
                u = e*X
            else:
                v = e*Y
        if (k==2 and u>=v) or (k==7 and v>=u):
            val = 0
        else:
            a = max(0,(C*u+D*v)/(C+D))
            val = C*(u-a)**2 + D*(v-a)**2
    elif k==5:
        E = W[k]
        z = (u+v)/(1+E/C+E/D)
        a,b = u-E*z/C, v-E*z/D
        if a<0:
            a,b = 0, D*v/(D+E)
        if b<0:
            a,b = C*u/(C+E), 0
        val = C*(u-a)**2 + D*(v-b)**2 + E*(a+b)**2
    else:
        E = W[k]
        if C*u/(C+E)>=v:
            val = E*C*u*u/(C+E)
        elif D*v/(D+E)>=u:
            val = E*D*v*v/(D+E)
        else:
            a = (C*u+D*v)/(C+D+E)
            val = C*(a-u)**2 + D*(a-v)**2 + E*a*a
    return s*(val-p)


def filter_signs(data,shapes,allowed):
    rows = classes(data,shapes,allowed)
    cases = set(groups(rows))
    signs = {(q,d) for g,d in cases for q in orientations(g)}
    counts = [len(rows),len(cases),len(signs)]
    for m,n in ((0,0),(100,0),(123,-29),(56,56)):
        l,r = Q(m,10000),Q(n,10000)
        cap = Q(907,100000)*(1+16*max(0,l,r)) + Q(1,10**9)
        signs = {(q,d) for q,d in signs if sum(cost(*v,l,r) for v in q)<=cap}
        counts.append(len(signs))
    assert counts==[67,119,528,20,8,6,4]
    half = [(18,2,0,-1)]
    seven = [(39,7,0,-1)]
    tails = [(39,3,0,0),(39,5,1,0)]
    cases = [2*half+[(18,k,-1,0)]*2+tails for k in (1,4)]
    cases.append(4*half+2*seven)
    cases.append(2*[(39,2,0,-1)]+2*seven)
    assert signs=={(tuple(sorted(q)),1) for q in cases}
    return tuple(tuple(sorted(q)) for q in cases[:-1])


@lru_cache(maxsize=1)
def patterns():
    if not __debug__:
        raise SystemExit("Assertions required")
    shapes = octmultipairshapes.shapes()
    allowed = octmultipairweights.reduced()
    inputs = (octmultisplit.projection(),octmultipairtrace.records(),
              octmultipairshapes.SOURCE.with_suffix(".txt"))
    with TemporaryDirectory() as name:
        exe,dst = Path(name)/"check",Path(name)/"cost.dat"
        execute([os.environ.get("CXX","c++"),"-std=c++17","-O3",
                 str(SOURCE),"-o",str(exe)],check=True)
        p = execute([str(exe),*map(str,inputs),str(dst)],
                    cwd=SOURCE.parent,stdout=PIPE,text=True,check=True)
        assert p.stdout.splitlines()==[
            "unit classes 32768 with odd projections 32768 reduction at eight 512",
            "q 16 unit subgroup 32768",
            "Class 0 72 67",
            "Class 1 108 67",
        ],p.stdout
        return filter_signs(dst.read_text(),shapes,allowed)


def run():
    assert len(patterns())==3
    print("Conductor 120. Angular costs leave three signed lists at (2,7).")


if __name__=="__main__":
    run()
