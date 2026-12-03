"""Exact 48<J<10000 silver two-pair compression sieve. No third-party packages."""
from fractions import Fraction as Q

# Elements are in the real embedding of Q(sqrt(2)).
def plus(x,y): return (x[0]+y[0],x[1]+y[1])
def neg(x): return (-x[0],-x[1])
def minus(x,y): return plus(x,neg(y))
def times(x,y): return (x[0]*y[0]+2*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def scale(x,c): return (x[0]*c,x[1]*c)
def num(c): return (Q(c),0)
def inv(x): return scale((x[0],-x[1]),Q(1,x[0]**2-2*x[1]**2))
def sign(x):
    a,b=x
    if a==0: return (b>0)-(b<0)
    if b==0 or (a>0)==(b>0): return (a>0)-(a<0)
    d=a*a-2*b*b
    return ((d>0)-(d<0))*((a>0)-(a<0))
def le(x,y): return sign(minus(y,x))>=0

def gamma(b):
    p,q=1,0
    for unused in range(b): p,q=p+2*q,p+q
    return (p,q,1) if b%2==0 else (2*q,p,2)

r=(0,Q(1,4))
rsq=num(Q(1,8))
answers={}
for b in range(1,6):
    p,q,e=gamma(b)
    for t in range(1,10001):
        J=(p*t,q*t)
        if le(num(10000),J): break
        if le(J,num(48)) or (t*2*p)%8: continue
        hJ=Q(2*p,e*t)
        hD=Q(1,2)-hJ
        if hD<=0: continue
        y=minus(scale(inv(J),2),num(hJ))
        ysq=times(y,y)
        larger=J if le(num(303),J) else num(303)
        xmin=num(-hD)
        xmax=plus(xmin,scale(inv(larger),2))
        # The minimum of x^2 over the interval is xmax^2 when xmax<0.
        if sign(xmax)<0 and not le(plus(ysq,times(xmax,xmax)),rsq): continue
        for n in range(-(e*t//8),e*t//8+1):
            z=(0,Q(2*n,e*t))
            if not le(plus(ysq,times(z,z)),rsq): continue
            if not le(ysq,times(plus(r,xmax),plus(r,z))): continue
            if not le(ysq,times(minus(r,xmin),minus(r,z))): continue
            answers[b,t,n]=hD
assert answers=={(2,24,2):Q(1,4), (2,28,2):Q(2,7), (3,38,6):Q(9,38),
                 (3,40,7):Q(1,4), (3,44,8):Q(3,11), (4,136,12):Q(1,4)}
for (b,t,n),hD in answers.items():
    p,q,e=gamma(b)
    if hD==Q(1,4):
        assert n==q
        continue
    J=(t*p,t*q)
    y=minus(scale(inv(J),2),num(Q(1,2)-hD))
    z=(0,Q(2*n,e*t))
    # det(rI+M)>=0 implies x>=-r+y^2/(r+z)>-hD+2/2200.
    assert not le(times(y,y),times(plus(r,num(-hD+Q(2,2200))),plus(r,z)))
    for a in range(1,5):
        pa,qa,ea=gamma(a)
        tD=Q(2*pa,ea*hD)
        assert tD.denominator!=1 or int(tD)%4!=0
print('Six interval-compatible triples. Three balanced, three excluded by D/4 integrality.')
