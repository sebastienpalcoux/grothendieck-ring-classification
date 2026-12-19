"""A repeated static length and a mass bound at eight."""
from silverdata import indicators,moving
from signedone import root
from fractions import Fraction as Q
from itertools import combinations_with_replacement as reps
from silvertwojoin import stat
from silvertwotiny import square

def vals(L,A):
    x=1-Q(2,L)
    Y=A
    P=Q(1,Y)+Q(4,10**7)
    P0=P*2
    assert 1+x-2*P0-root(8*(Q(2,L)+4*P0))>root(Q(3,2))
    rows=[]
    for i,b,w,d in moving(Y,0):
        if w<x-Q(722,1000)-Q(1,1000):continue
        if d+max(0,x-w)**2/Q(205,100)>=Q(1,2):continue
        rows.append((i,b,w,d))
        if d+Q(95,100)*max(0,x-w-2*P)**2>=Q(1,2):continue
        for a,v,q,e,c,z in indicators(i,b):
            U=Q(1,2)-2*(z+e)**2
            if U<=0 or abs(q)==1:continue
            if 1+x-w-q<=root(2*U)+2*P+root((8-c)*(Q(2,L)+4*P)):
                yield i,b,w,q
    for (i,b,w,d),(j,k,v,h) in reps(rows,2):
        t=max(0,x-w-v)
        if d+h+24*t*t>=Q(1,2) or 1-w-v<=Q(1,2000):continue
        for a,u,q,e,c,z in indicators(i,b,(i,b)==(j,k)):
            for a0,u0,q0,e0,c0,z0 in indicators(j,k,(i,b)==(j,k)):
                r=Q(1,2)-2*((z+e)**2+(z0+e0)**2)-23*t*t
                if abs(q)==1 or abs(q0)==1 or r<=0 or c+c0>8 or q*q+q0*q0>1:continue
                P=Q(4,10**7)
                if 1+x-w-q-v-q0<=root(r)+2*P+root((8-c-c0)*(Q(2,L)+4*P)):
                    yield i,b,j,k,a,u,a0,u0

def static(y):
    for g in range(4,8):
        for h in range(g,44):
            if not square(g*h) and not square(2*g*h):continue
            if g in (5,6):continue
            x=1-Q(1,g)-Q(1,h)
            if x>Q(723,1000)+y:continue
            for a,b,z,p,d,D in stat((g,h)):
                if z<=0:continue
                yield g,h,a,b,x,z,p,d


def tiny(y):
    L=list(static(y))
    eta=Q(4,10**7)
    for i,k,w,d in moving(10000,3):
        if i<2:continue
        for g,h,a,b,x,z,p,d0 in L:
            r=x-w
            t=r-y
            if r<=0 or 24*max(0,t)**2+d>=Q(1,2):continue
            for A,D,q,e,c,v in indicators(i,k):
                if c>p or q*q>d0 or (z-q)**2>r*(p-c):continue
                err=2*eta+y+root((y+4*eta)*(p-c))
                O=min((Q(1,2)-2*(v+sg*e)**2-max(0,abs(r+sg*(z-q))-err)**2)/2
                      for sg in (-1,1))
                if 2*O<=23*max(0,t)**2:continue
                if g==4 and a==2 and h<36:
                    if t>=Q(87,1000):continue
                    if (66*max(0,t)**2+(Q(1,2)-r)**2-Q(1,24)+2*(v*v+e*e)+
                        max(0,abs(z-q)-root((y+4*eta)*(p-c)))**2>=Q(1,2)):continue
                yield g,h,a,b,i,k,q,O

def tail(y):
    for g,h,a,b,x,z,p,d in static(y):
        U=Q(101,10**6)
        err=2*U+y+root(p*(y+4*U))
        if x+z<1+err:
            yield g,h,a,b


def run():
    assert not list(vals(128,5000))
    y=Q(1,5000)
    assert not list(tiny(y))
    D=list(tail(y))
    assert all(g==4 and a==2 for g,h,a,b in D)
    print("Eight, repeated length below 128. Small mass tail tests",len(D))


if __name__=="__main__":
    run()
