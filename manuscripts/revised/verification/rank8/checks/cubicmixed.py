"""Moments between the two orders at cubic conductor seven."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import gcd,isqrt

from cubiccolumns import congruent,power,psd,rows,tabs,v2


def static(row,C,V):
    f,g,a,b=row
    def corner(M):
        return (f*M[0][2],g*M[0][3],g*M[1][2])
    return (f*f,0,g*g),corner(C),corner(V)


def ps(a,b,c):
    return a>=0 and c>=0 and a*c>=b*b


def gram(cols,weights):
    assert len(cols)==len(weights)
    return tuple(sum(z*t[i]*t[j] for t,z in zip(cols,weights))
                 for i,j in ((0,0),(0,1),(1,1)))


@lru_cache(None)
def ptest(row,C,V,G):
    # The two supplementary columns only.
    N,A,D=static(row,C,V)
    W=list(zip(N,A,D,G))
    for h in (1,2):
        if not ps(*(n+c+(h-1)*v-(1+h)*g for n,c,v,g in W)):
            return False
    for j,f in enumerate(row[:2]):
        i=j*2
        if power(f) and N[i]+2*A[i]+D[i]<4*G[i]:
            return False
        if f%2:
            p={7:7,9:3}[f]
            if N[i]+(p-1)*A[i]<p*G[i]:
                return False
    if all(map(power,row[:2])):
        if not ps(*(n+2*c+v-4*g for n,c,v,g in W)):
            return False
    # Gram of 1 and cosine off induction, doubled.
    a,b,c=[2*(n-g) for n,_,_,g in W]
    i,j,k=[2*(c-g) for _,c,_,g in W]
    l,t,w=[n+v-2*g for n,c,v,g in W]
    return psd([[a,b,i,j],[b,c,j,k],[i,j,l,t],[j,k,t,w]])


def tight(area,more):
    """Intersect with l+p*t <= Q <= h+p*t, by elimination."""
    if not area:return
    (l,h),lines=area
    for p,j,k in more:
        if j>k:return
        for q,u,v in lines:
            if p==q:
                if j>v or k<u:return
            elif p>q:
                h=min(h,Q(v-j,p-q))
                l=max(l,Q(u-k,p-q))
            else:
                l=max(l,Q(v-j,p-q))
                h=min(h,Q(u-k,p-q))
            if l>h:return
        lines=lines+[(p,j,k)]
    return (l,h),lines


def scalar_test(row,area,L,O):
    # L and O are lower bounds throughout a box.
    f,g,a,b=row
    T=1-Q(1,f)-Q(1,g)
    Y=1-Q(a,f)-Q(b,g)
    n=Q(3,7)-2*O+Q(1,1000)
    z=4*(5*n-(T+Y)**2)
    if z<0:return
    v=Q(1+isqrt((10**14*z.numerator)//z.denominator),10**7)
    low=max((T+Y-v)/5,3*L-1)
    up=min((T+Y+v)/5,Q(873,1000)*(1-7*O)+Q(1,5000))
    return tight(area,[(-1,low,up)])


def params(e,d,old,new):
    # A high equal pair is expanded to any new cutoff for the congruences.
    if e==old:
        assert d==e
        for z in range(e,max(e,new)+1):
            yield z,z
    else:
        yield e,d


def option(f,h,e,i,b):
    # x=f*2S, y=h*2S for a signed and an ordinary label.
    p=h//gcd(f,h)
    for y in range(-h+p,h,p):
        x=y*f//h
        if (b==0 or power(f)) and x%2!=(v2(h)==e):continue
        if (i==0 or power(h)) and y%2!=(v2(f)==e):continue
        yield x,y


@lru_cache(None)
def pairs(row,h,e,d,i,B,C):
    f,g=row[:2]
    u=v2(h)
    if u>e:return ()
    if h%2:
        # The ordinary singleton sees the signed column of its mate.
        a=B[3]
        assert h==row[a]
        x,y,k=C[0][2+a],C[1][3-a],C[a][1]
        return ((x,y,k),)
    out=[]
    for x,l in option(f,h,e,i,B[2]):
        for y,n in option(g,h,e,i,B[3]):
            k=h-l-n-3
            if k%3:continue
            k//=3
            if (k<<d)%(1<<u):continue
            if (power(h) or i==0) and k%2!=(e==d):continue
            if B[1]==0 and ((k<<d)>>u)%2!=(u==e):continue
            if 3+3*k*k+l*l+n*n>h*h:continue
            if power(h) and sum(z for z,j in zip((3,3*k,l,n),B) if j==1)!=i*h:
                continue
            out.append((x,y,k))
    return tuple(out)


def tritem(row,h,col):
    x,y,k=col
    f,g=row[:2]
    assert x*h%f==y*h%g==0
    return ((1,k,x*h//f,y*h//g),h)


def uvalues(row,u,e,dd,idx,b):
    # Positive entries at the Perron positions.
    f=row[u]
    for x in range(1,1+isqrt(f*f//3)):
        if (not b[u+2] or power(f)) and x%2!=(dd==e):continue
        if (x<<dd)%(1<<v2(f)):continue
        if not idx and ((x<<dd)>>v2(f))%2!=(e==v2(f)):continue
        yield x


def blocksum(X,weights,I,C,B):
    for j in (0,1):
        t=sum(q[j]*n for q,z,n in zip(X,I,weights) if z)
        r=sum(z*i for z,i,h in zip(C[j],(3,3,1,1),(0,1,2+j,3-j)) if B[h])
        if t!=r:return False
    return True


def schur_segment(M,x,y,z,l):
    # Uniform lower bound on the upper left entry for off-diagonal
    # vector (x,y)+d*(z,l), 0 <= d <= 1, and lower corner M.
    a,b,c=M
    if not ps(a,b,c):return
    det=a*c-b*b
    if det:
        alpha,beta,gamma=Q(c,det),-Q(b,det),Q(a,det)
    else:
        # If the necessary null-vector equation is constant, impose it.
        if c*x*x-2*b*x*y+a*y*y>0 and c*z*z-2*b*z*l+a*l*l==0:return
        if a:alpha,beta,gamma=Q(1,a),0,0
        elif c:alpha,beta,gamma=0,0,Q(1,c)
        elif (x and z==0) or (y and l==0):return
        else:return Q(0)
    u=alpha*z*z+2*beta*z*l+gamma*l*l
    v=alpha*z*x+beta*(x*l+y*z)+gamma*l*y
    d=max(0,min(1,-Q(v,u))) if u else 0
    x+=d*z
    y+=d*l
    return alpha*x*x+2*beta*x*y+gamma*y*y


def add_triple(row,area,L,C,V,X,G,h,dh):
    # The two normalized cross entries of the projection Gram matrix
    # range on the segment Z + [0,1]*W.
    if not area:return
    N,A,D=static(row,C,V)
    Z=tuple(sum(x[j]*w for x,w in zip(X,h)) for j in range(2))
    W=tuple(sum(x[j]*w for x,w in zip(X,dh)) for j in range(2))
    def lower(r,t,k,w):
        M=[r*n+t*x+k*v-w*g for n,x,v,g in zip(N,A,D,G)]
        x,y=[t+k*v-w*q for v,q in zip(row[2:],Z)]
        z,l=[-w*d for d in W]
        b=schur_segment(M,x,y,z,l)
        if b is not None:
            return w*L-r+3*b
    o=lower(1,1,1,3)
    if o is None:return
    area=tight(area,[(-1,o,5)])
    if not area:return
    z=lower(1,1,0,2)
    if z is None or z>area[0][1]:return
    area=(max(area[0][0],z),area[0][1]),area[1]
    for b in (0,1,-1,2,-2,3,-3):
        # (b+2*cosine)^2
        r=b*b+2
        t=4*b
        k=2
        w=(b+2)**2
        a=lower(r,t,k,w)
        if a is None:return
        area=tight(area,[(-Q(t,k),Q(a,k),10)])
        if not area:return
    return area
