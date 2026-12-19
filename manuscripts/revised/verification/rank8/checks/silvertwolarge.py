"""Two supplementary signed pairs at eight, t <= .0005, both large."""
from fractions import Fraction as Q

from signedone import divs,root
from silverdata import B,C,T,f,primitive
from silvertwotiny import fixed


def pairs(t=Q(1,2000),Y=20000):
    for g,h,a,b,x,z,p,R in fixed(t,400):
        if z<=0:
            assert x+t<1
            continue
        u=x+z-t-Q(4,Y)-root((t+Q(8,Y))*p)
        if u<1:
            yield g,h,a,b,(1-u*u)/4


def four():
    # s=1/4 and the lengths 8,18. The index e must repeat.
    for n in (6,10,14,18):
        d=4*C[n]
        for e in range(5,n):
            for q in range(1,776):
                k=d*q
                a=q*q*B[e]
                if a*a+1>=a*T[n-e]:
                    break
                if k<=100000 or not 2000*C[e]<=k<1200000*C[e] or k%18 or pow(d,q.bit_length(),q):
                    continue
                for r in divs(k):
                    if 10*r*C[e]<k or 10*r*C[e]>8*k or not f.big(e,k//r,20000):
                        continue
                    for j in range(5,n):
                        l,w=divmod(k-k//8-k//18-(1+r)*C[e],C[j])
                        if w or l<=0 or k%l:
                            continue
                        if (1+r+l*(j==e))%primitive(n):
                            continue
                        yield n,e,q,r,j,l


def run():
    L=list(pairs())
    M=sorted((g,h,a,b) for g,h,a,b,O in L if g%2 or h%2 or g<8)
    print("Eight, t at most .0005, both above 20000",len(L),"static records")
    print("  odd length or length below eight",M)
    assert M==[(5,20,1,10),(5,20,1,12),(6,6,2,2),(6,12,2,6),(6,24,2,10),(6,24,2,12)]
    assert all(O<Q(79,1000) and (O<Q(6,100) or (g,h,a,b)==(8,18,4,8))
               for g,h,a,b,O in L if g>=8 and not (g%2 or h%2))
    assert min(primitive(n) for n in range(22,160,4))==1370881
    assert not list(four())


if __name__=="__main__":
    run()
