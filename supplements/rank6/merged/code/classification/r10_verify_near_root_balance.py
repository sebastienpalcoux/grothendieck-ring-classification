"""Certified linear separation of eight unbalanced unitary C5+40 root choices.

Floating-point least squares only proposes a rational separating functional.
All inequalities establishing separation are verified with integer balls.
"""
from collections import Counter
from functools import cache
from itertools import product
from math import isqrt
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
src=next(x for x in (here/'verify_near_izumi.py',here/'r9_verify_near_izumi.py') if x.exists())
from collections import deque
from runpy import run_path
native=run_path(str(src))['relations']
def relations(key,e):
    yield from native(key,e)
    for t in range(4):
        h=[int(v//2==t) for v in key]
        j=3*(h[0]+h[1]-h[2]-h[3])//2
        yield tuple(v^(v//2==t) for v in key),j,0
        yield key,j+3*sum(n*(v%2) for v,n in zip(key,h)),0

def invariant_generators(e):
    seen=set()
    for start in product(range(8),repeat=4):
        if start in seen or any(v%2 for v in Counter(i//2 for i in start).values()):continue
        queue=deque([start]);values={start:(0,0)};lines=set();zero=False
        while queue:
            v=queue.popleft();phase,flip=values[v]
            for w,exp,conj in relations(v,e):
                a=(exp+(-1 if conj else 1)*phase)%6;b=conj^flip
                if w not in values:
                    values[w]=a,b;queue.append(w);continue
                prev,j=values[w]
                if j==b:
                    if a!=prev:zero=True
                else:lines.add(((a-prev)*(-1 if j else 1))%6)
        seen.update(values)
        if zero or len(lines)>1:continue
        for direction in lines or (0,3):
            yield {v:(2*a+(-1 if j else 1)*direction)%12 for v,(a,j) in values.items()}

S = 1 << globals().get("precision_bits", 100)
def ceildiv(a,b):return -((-a)//b)
class Ball:
    __slots__=('r','i','e')
    def __init__(self,r=0,i=0,e=0):self.r,self.i,self.e=r,i,e
    def __add__(x,y):
        if isinstance(y,int):return Ball(x.r+y*S,x.i,x.e)
        return Ball(x.r+y.r,x.i+y.i,x.e+y.e)
    __radd__=__add__
    def __neg__(x):return Ball(-x.r,-x.i,x.e)
    def __sub__(x,y):return x+-y
    def __rsub__(x,y):return -x+y
    def __mul__(x,y):
        if isinstance(y,int):return Ball(x.r*y,x.i*y,x.e*abs(y))
        e=(abs(x.r)+abs(x.i))*y.e+(abs(y.r)+abs(y.i))*x.e+2*x.e*y.e
        return Ball((x.r*y.r-x.i*y.i)//S,(x.r*y.i+x.i*y.r)//S,1+ceildiv(e,S))
    __rmul__=__mul__
    def __truediv__(x,n):
        assert isinstance(n,int) and n>0
        return Ball(x.r//n,x.i//n,1+ceildiv(x.e,n))
    def bar(x):return Ball(x.r,-x.i,x.e)
    def sqrt(x):
        assert abs(x.i)<=x.e and x.r>x.e
        z=isqrt((x.r-x.e)*S);b=1+isqrt((x.r+x.e)*S)
        return Ball((z+b)//2,0,1+(b-z)//2)
Z=Ball();ONE=Ball(S);I=Ball(0,S)
s5=(5*ONE).sqrt();phi=(1+s5)/2;invS5=s5/5;invD=(9*s5-20)/5
c36=phi/2;s36=(1-c36*c36).sqrt();c30=(3*ONE).sqrt()/2
root=c36*c30+s36/2+I*(s36*c30-c36/2)
roots=[ONE]
for i in range(59):roots.append(roots[-1]*root)
def rt(x):return roots[x%60]
def q(x):return rt(12*x)
def av(g):return q(2*g*g)
@cache
def fdir(e,odd):
    w=[Z]*5
    if odd:w[1]=I*q(-1);w[4]=-w[1]
    else:w[0]=ONE
    m=[[q(i*j-2*i*i)*rt(-10*e)*invS5 for j in range(5)]for i in range(5)]
    v=[sum(a*b for a,b in zip(row,w))for row in m]
    u=[sum(a*b for a,b in zip(row,v))for row in m]
    f=[(i+j+k)/3 for i,j,k in zip(w,v,u)]
    assert max(max(abs(i.r),abs(i.i))-i.e for i in f)>S//100
    return f
gencols=[]
for e in (1,3,5):
    for odd in ([False] if e==3 else [False,True]):
        for vs in invariant_generators(e):
            if any(r==t or s==u or t==u^1 or (r==u and s==t) for r,s,t,u in vs):
                f=fdir(e,odd);gencols.append({k:[rt(5*h)*v for v in f] for k,h in vs.items()})
assert len(gencols)==50

def setup(ss):
    kappas=[rt(40)]*4+[rt(20)]*4
    sc=(21-12*phi).sqrt()
    Rs=[]
    for i,k in enumerate(kappas):
        X=(-1+(-1 if i<4 else 1)*sc)/2;Y=-1-X
        u=(X+ss[i]*I*(4-X*X).sqrt())/2
        v=(Y+(1 if i<4 else -1)*ss[i]*I*(4-Y*Y).sqrt())/2
        h=[ONE,u,v,v.bar(),u.bar()]
        Rs.append([[-k.bar()*invS5*h[-s%5]*q(-2*j*j-s*j) for j in range(5)] for s in range(5)])
    @cache
    def j2(k,g,u):return (-1)**u*kappas[u].bar()*invS5*q(-k*g)
    @cache
    def kb(k,j,u):return sum(j2(k,x,u)*Rs[u][x][j].bar()for x in range(5))
    @cache
    def trco(k,b,r,s):
        a=(k-b)%5
        return av(-b)*sum(Rs[r][a][j]*Rs[s][b][(j+b)%5].bar()*q(a*(j+b)) for j in range(5))
    @cache
    def capco(a,b,g,u):return q(g*(a+b))*av(-b)*kb((a+b)%5,g,u)
    def column(data,target=False):
        out=[]
        def raw(r,s,t,u,g):
            arr=data.get((r,s,t,u))
            return Z if arr is None else arr[g%5]
        for s,u in product(range(8),repeat=2):
            if target:
                val=-invD if s==u else Z;out.extend([val,val])
            else:out.extend([sum(raw(i,s,i,u,0) for i in range(8)),sum(raw(s,i,u,i,0)for i in range(8))])
        for a,b,r in product(range(5),range(5),range(0,8,2)):
            k=(a+b)%5
            if target:out.append((Rs[r][a][-b%5]-invD*av(-k).bar())*av(-b))
            else:out.append(sum(capco(a,b,g,u)*raw(r,r^1,u^1,u,g-b)for g,u in product(range(5),range(8)) if (r,r^1,u^1,u) in data))
        for k in range(5):
            if target:
                rowloss=sum(j2(k,i,u).bar()*Rs[u][j][i].bar()*j2(k,j,u) for u,i,j in product(range(8),range(5),range(5)))
                out.append(8*sum(Rs[u][j][j].bar() for u in range(8)for j in range(5))-40*invD*av(-k).bar()-5*invD*rowloss)
            else:out.append(sum(trco(k,b,r,s)*raw(r,s,s,r,k-2*b)for b,r,s in product(range(5),range(8),range(8)) if (r,s,s,r) in data))
        return [x if isinstance(x,Ball) else x*ONE for x in out]
    return [column(v) for v in gencols]+[column({},True)]

def check(ss,expected):
    cols=setup(ss)
    intervals=[]
    for col in cols:
        intervals.append([(w.r,w.e)for w in col]+[(w.i,w.e)for w in col])
    d=np.array([[v/S for v,e in col] for col in intervals]).T
    A,y=d[:,:-1],d[:,-1]
    x=np.linalg.lstsq(A,y,rcond=1e-9)[0];v=A@x-y
    if not expected:
        assert np.linalg.norm(v)<1e-8
        return
    # This is only a proposed integer vector. All dot products below are exact bounds.
    w=[int(round(a*10**9))for a in v]
    def interval_dot(col):return sum(q*t for q,(t,e) in zip(w,col)),sum(abs(q)*e for q,(t,e) in zip(w,col))
    a,b=interval_dot(intervals[-1]);lower=abs(a)-b
    sums=[interval_dot(col)for col in intervals[:-1]]
    upper=100*sum(abs(a)+b for a,b in sums)
    assert lower>upper and lower>0
    print('Separated',sum(x==1 for x in ss[:4]),sum(x==1 for x in ss[4:]),'margin >',lower//max(1,upper),flush=True)
if __name__=='__main__':
    for u,v in product((0,2,4),repeat=2):
        ss=[1]*u+[-1]*(4-u)+[1]*v+[-1]*(4-v)
        check(ss,(u,v)!=(2,2))
