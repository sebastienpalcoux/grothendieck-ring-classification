"""A large rational signed codegree with a nonrational X-value."""
from fractions import Fraction as Q
from itertools import product
from math import gcd,isqrt,lcm

from signedone import divs,root
from silverdata import f,T,C,B,M,moving
from silveronelow import determinant


def pairs(M=10000,sn=730):
    for a in range(4,8):
        b=a
        while 1-Q(1,a)-Q(1,b)-Q(2,M)<Q(sn,1000):
            x=1-Q(1,a)-Q(1,b)
            for p in (0,1):
                if determinant(0,p,(a,b,8,8),8):
                    yield a,b,x,p
            b+=1

def labels():
    for a,g,x,par in pairs():
        for j,b,w,d in moving(10000,3):
            if j<2:
                continue
            y=x-w
            if not Q(1,200)<y<Q(15,100):
                continue
            if d+23*(y-Q(2,10000))**2>=Q(1,2):continue
            yield a,g,j,b,y.numerator,y.denominator,par

def short():
    L=list(labels())
    # The large value of lim also covers h=1 at even signed index.
    for n,e,q,d,z,u in f.gaps(200,10**10,51):
        if e<5:continue
        U=q*C[n]
        for a,g,j,b,N,R,p in L:
            if j>=n or (e+j-p)%2:continue
            for h in divs(gcd(b*z,R*C[e])):
                k,r=divmod(R*(C[e]+2*h),N)
                if r or k%lcm(b,a,g,4*h,f.Hn[e],q*f.Hn[n]) or k<=10000*h or k>=200*C[e]:
                    continue
                if (M[e]+(k//b)*M[j])%k or 2*U>=k or pow(B[n]*(k//q),k.bit_length(),k):
                    continue
                if 4*b*d*d*(h*h*B[e]-1)%(B[e]*k):continue
                if h*h*B[e]==1 and (4*b*b*d*(C[e]**2-4))%(k*k):continue
                if U+4*h>=k-k//a-k//g:continue
                yield a,g,j,b,n,e,q,k,h


def long():
    def entries(f):
        if f%2:
            return [1]
        a=isqrt(f*f//2)
        return range(-2*(a//2),a+1,2)

    for a,g,X,_ in pairs(10000,722):
        if (a,g)==(5,10):
            continue
        x=X-Q(2,10000)
        for r,s in product(entries(a),entries(g)):
            if a==g and r<s:
                continue
            z=1-Q(r,a)-Q(s,g)
            p=8-Q(r*r,a)-Q(s*s,g)
            if 2*(Q(r*r,a*a)+Q(s*s,g*g))>1 or z<=0 or z*z>p*X:
                continue
            U=Q(1,10000)+Q(1,250000)
            err=2*U+root(p*(Q(2,10000)+4*U))
            def bound(h):
                B=Q(999,1000)*(1-Q(h*h,10000))
                A=23+B
                return A*B*x*x/(A+B)+max(Q(0),z+Q(h,100)*x-err)**2/2
            if all(bound(h)<Q(1,2) for h in (25,50)):
                yield a,g,r,s


def run():
    L=list(labels())
    print("Eight, irrational X above 10000. Short J, labels, maximum scale and numerator",
          len(L),max(z[3] for z in L),max(z[4] for z in L))
    assert not list(short())
    Z=sorted(long())
    print("  large J, two small static lengths and evaluations",Z)
    assert Z==[(4,4,2,0),(4,8,2,2),(4,16,2,4),(4,16,2,6),
               (4,18,2,6),(4,18,2,8),(4,32,2,14)]


if __name__=="__main__":
    run()
