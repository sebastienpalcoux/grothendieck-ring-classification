"""Projective directions for line 2 at conductor 40. Integer arithmetic only."""
from itertools import product
from math import isqrt
if not __debug__:
    raise RuntimeError('Enable assertions.')

def norms(e):
    # Possible norms x+y phi from F to Q(sqrt(5)).
    for y in range(-4096,4097):
        for j,t in product((1,5,25,125),(-1,1)):
            z=5*y*y+4*(4**e)*j*t
            if z<0:continue
            s=isqrt(z)
            if s*s!=z:continue
            yield (s-y)//2,y
            if s:yield (-s-y)//2,y

def directions(e):
    g=range(-64,65)
    D={}
    for u,v in product(g,g):
        s=u*u+v*v;t=v*v+2*u*v
        # (3-phi)(u+v phi)^2
        D[3*s-t,2*t-s]=s,t
    N=list(norms(e))
    # Signs of the two relative components do not matter in the bound.
    for b,d in product(g,g):
        if b<0 or (b==0 and d<0):continue
        m=b*b+d*d;l=d*d+2*b*d
        for x,y in N:
            a=D.get((m-x,l-y))
            if a is None:continue
            s,t=a
            # Recover parities v=t, u=s+t modulo two.
            if (b+t+e)%2!=1 or (d+s)%2:continue
            yield abs(2*b+d),abs(d),s,t

def check(e):
    M=10**12
    h=isqrt(5*M*M)
    targets=[(2,0,1,1)] if e else [
        (2,0,0,0),(0,2,0,0),(0,0,1,1),(0,2,2,0),(2,0,2,0),(2,2,2,0)]
    count=0
    for a,d,s,t in directions(e):
        count+=1
        # Upper bounds for 2 M times the two absolute coordinates of L.
        k=abs(2*t-s)
        u=isqrt((5*M*s+(h+1)*k)*M//2)+1
        v=isqrt((5*M*s-h*k)*M//2)+1
        norm=2*a*a+15*d*d+30*s  # 12 times the squared length
        for i,j,m,n in targets:
            if not (j or m or d or s):continue  # pure A
            if not (i or m or a or s):continue  # pure B
            # Absolute inner product multiplied by 6 M.
            dot=(2*a*i+3*d*j)*(h+1)+6*(u*m+v*n)
            # Three times the target length squared, less three times the bound.
            rhs=10*i*i+3*j*j+6*(m*m+n*n)-(4 if not (j or m) else 2)
            assert dot*dot < norm*rhs*M*M
    return count
def run():
    a,b=check(0),check(1)
    assert (a,b)==(421,961)
    print('Directions checked',a,b)


if __name__=='__main__':
    run()
