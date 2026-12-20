"""Four and a large quadratic codegree. Rational bounds in two variables."""
from fractions import Fraction as F
from functools import cache
from math import prod
from quarticfour import high, ds, cyclic, factors, ordp, oddpart, root, H2, indicators, TWO

LIMIT=10**6
EPS=F(1,10**7)
DIRS=tuple(TWO)+tuple((l,n) for n in (-5,5) for l in range(1,21))

def indices(ph):
    return [0] if cyclic(ph)>1 else [0,1,2]

@cache
def ab(ph,i,l,n):
    h=H2(ph[i],l,n)
    C=sum(root(H2(q,l,n)) for j,q in enumerate(ph) if i!=j)+EPS
    err=F(2*l,LIMIT)+2*abs(n)*root(F(8,LIMIT))
    return C,h,err

def basic(ph,i,l,n):
    C,h,err=ab(ph,i,l,n)
    return C+root(3*h/2)+err

@cache
def parts(d):
    return [v for v in range(1,d+1) if d%v==0 and
            all(t==1 for t in factors(v).values()) and
            all(v%l==0 or pow(v,(l-1)//2,l)==1 for l in factors(d) if l>2)]

def valid(ph,d,h,v):
    if cyclic(ph)%oddpart(h*d*v):return False
    return not (ordp(h*d*v*prod(ds(ph)))%2 and any(a%2 for a in ds(ph)))

def pairs():
    profiles=[(ph,i)for ph in high() for i in indices(ph)]
    assert max(basic(ph,i,2,1)for ph,i in profiles)<F(226,100)
    HC=[(h,c)for h in range(8,168) if h!=20 and h%4!=2
        for c in indicators(h,1) if 25*(2+c)>6*h]
    for ph,i in profiles:
        d=ph[i][0]
        z=basic(ph,i,2,1)
        for h,c in HC:
            if F(5,2)-F(2+c,h)>z:continue
            if not any(valid(ph,d,h,v) for v in parts(d)):continue
            if all(F(3*l,4)+n-F(l+n*c,h)<=basic(ph,i,l,n)for l,n in TWO):
                yield ph,i,h,c

def clip(poly,A,B,C):
    """Intersect with A*z+B*b<=C."""
    if not poly:return []
    out=[]
    def val(p):return A*p[0]+B*p[1]-C
    u=poly[-1];t=val(u)
    for v in poly:
        w=val(v)
        if t*w<0:
            out.append(tuple((t*y-w*x)/(t-w) for x,y in zip(u,v)))
        if w<=0:out.append(v)
        u,t=v,w
    return out

@cache
def quad(ph,i,h,c):
    a=F(3,4)-F(1,h)
    u=1-F(c,h)
    P=[(F(z,2),F(b))for z,b in [(0,-2),(1,-2),(1,2),(0,2)]]
    for l,n in DIRS:
        C,H,err=ab(ph,i,l,n)
        r=l*a+n*u
        sign=1 if r>=0 else -1
        v=abs(r)-C-err
        if v>0 and 2*v*v>3*H:return []
        low,up=-root(H/2),root(H/2)
        if v>0 and 2*v*v>H:
            g=root(3*H-2*v*v)
            low,up=(v-g)/3,(v+g)/3
        P=clip(P,sign*l,sign*n,up+err)
        P=clip(P,-sign*l,-sign*n,err-low)
        if not P:return []
    P=clip(P,1,0,a-F(1,4))
    return clip(P,2,1,u-1+2*a)

def region(ph,i,h,c,t=2):
    a=F(3,4)-F(1,h)
    u=1-F(c,h)
    P=clip(quad(ph,i,h,c),-2,1,u-2*a+1-F(1,t))
    P=clip(P,0,-1,root(1-4*F(c,h)**2)-u)
    return P


def forbidden(h,c,X,Y):
    # quadratic majorants for induced 4S-V and S and V
    u=h-4-2*X
    v=h-4*c-2*Y
    p=8+u*u+2*X*X
    q=8*c*c+v*v+2*Y*Y
    return (2*u>h+v or 2*p>h*(h+u) or 2*p>h*(h+v) or q>h*h or
        8*(4-c)**2+(4*u-v)**2+2*(4*X-Y)**2 > h*(5*h+4*v))
def polys(h,c,X,Y):
    # matrices on H,U, U=H+w
    d=F(h)
    def first(v,t):
        return (1-(4*v+2*t)/d, 1-4*v/d, 3-4*v/d,-4)
    S=first(1,X)
    V=first(c,Y)
    def gram(v,t):
        # degree 0,1 coeffs of cross entry, degree 0,1,2 for bottom
        a,b,_,_=first(v,t)
        return (a*a+(2*t*t+8*v*v)/d**2, a*b+2*t/d+8*v*v/d**2,
                (-4*t+8*v)/d, b*b+2+8*v*v/d**2,-8+16*v/d,16)
    G=gram(1,X);J=gram(c,Y)
    def M(x,y,z,g=0,j=0):
        # (d00,d01_0,d01_x,d01_y,d11_0,d11_x,d11_y,d11_xx,d11_yy)
        return (x+y*S[0]+z*V[0]+g*G[0]+j*J[0],
                x+y*S[1]+z*V[1]+g*G[1]+j*J[1],g*G[2],j*J[2],
                3*x+y*S[2]+z*V[2]+g*G[3]+j*J[3],
                -4*y+g*G[4],-4*z+j*J[4],16*g,16*j)
    yield M(1,-2,1)
    yield M(1,1,0,-2)
    yield M(1,0,0,0,-1)

def slice_mat(P,M,n=3):
    a,b,c,d,t,u,v,g,j=M
    if a<0 or not P:return []
    if a==0:
        P=clip(clip(P,c,d,-b),-c,-d,b)
        a,b,c,d=1,0,0,0
    r=a*t-b*b;s=a*u-2*b*c;w=a*v-2*b*d
    k=a*g-c*c; l=-2*c*d;o=a*j-d*d
    assert k<=0 and o<=0 and l*l<=4*k*o
    for i in range(n):
        if not P:return []
        x=sum(p[0] for p in P)/len(P)
        y=sum(p[1] for p in P)/len(P)
        P=clip(P,-s-2*k*x-l*y,-w-2*o*y-l*x,r-k*x*x-l*x*y-o*y*y)
    return P
def check(P,h,c):
    yy=[]
    for X in range(-h,h+1,2):
        for Y in range(-h,h+1,4):
            if forbidden(h,c,X,Y):continue
            p=P
            for M in polys(h,c,X,Y):
                if p:p=slice_mat(p,M)
            if p:yy.append((X,Y))
    return yy

def run():
    B=list(pairs())
    print("Four with a large quadratic member, coarse bound",len(B))
    assert len(B)==30
    done=set()
    for ph,i,h,c in B:
        prof=(ds(ph),ph[i][0])
        print("  coarse",prof,h,c)
        assert prof in [((5,8,40),5),((5,8,40),8),((5,15,15),5)]
        if h==36:
            assert c>=8
            continue
        if h==100:
            assert c>=24
            continue
        if h in (8,9):
            done.add((prof,h,c))
            continue
        assert h in (16,32,64,80)
        if (2*c-h-4)%8:continue
        P=region(ph,i,h,c)
        if not P:continue
        assert not region(ph,i,h,c,1)
        Y=check(P,h,c)
        print("   polygon at t=2, remaining matrices",len(P),len(Y))
        assert not Y
    print("  remaining",sorted(done))
    assert done=={(((5,8,40),8),8,2),(((5,15,15),5),9,1)}


if __name__=="__main__":run()
