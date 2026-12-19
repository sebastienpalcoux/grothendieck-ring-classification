"""The dyadic block at the negative six."""
from fractions import Fraction as Q
from math import lcm,isqrt
from twoforms import fundamental,ord2,sf
from twoextra import seq,square
from tritails import val
from trimove import rho
from tritwo import upper


def pairs(c):
    # partner of the six, rational or moving
    for h in range(12,512,24):
        yield 0,h,Q(2,h)
    for a,i in ((8,2),(12,1),(12,3),(24,1)):
        if a!=c:continue
        t,B,C=seq(c)[i]
        w=3 if c%8==0 else 2
        for k in range(6,512,6):
            if 2*ord2(k)+ord2(B)!=w+1:continue
            if k*k*B%c or k*B*C%c:continue
            r=Q(C,k)
            if r<Q(1,2):yield i,k,r


def shared_six():
    for c in range(5,282):
        if not fundamental(c):continue
        for i,k,r in pairs(c):
            assert r<=Q(1,6)
            for j in (1,2):
                M=seq(c)[j][1]
                n=next(n for n in range(i+1,12) if seq(c)[n][1]==M and
                       (seq(c)[1][0]%2==0 or n%3==0))
                t=seq(c)[n][0]
                for f in range(5,128):
                    if f%2==0 and f%4:continue
                    if not i:
                        d=sf(2*c*M*f)
                        if ord2(d)!=1 or 4*d>k or 2*k%(4*d):continue
                    elif not square(2*M*seq(c)[i][1]*f):
                        continue
                    s=Q(1,2)-Q(1,f)-r
                    if c*(s*s*rho(t)+(r*r*rho(seq(c)[i][0]) if i else 0))>1:
                        continue
                    L=lcm(12,k,f)
                    p=min(s/t,2/(L*L*s))
                    high=upper(c,s,p)
                    for b in ((1,) if f%2 else val(f,8)):
                        q=Q(5,6)-r-Q(b,f)
                        u=Q(1,6)+r
                        if q>high or q*q+2*Q(b*b,f*f)+u*u>1:continue
                        if u*u/r+q*q/s+Q(b*b,f)>8:continue
                        yield c,M,i,k,f,b,q



def final_tests(z):
    c,M,i,k,f,b,q=z
    if not i:
        r=Q(2,k)
        s=Q(1,2)-Q(1,f)-r
        if k==12:
            assert 4*sf(2*c*M*f)==8
            return
        # A different quadratic character field, hence equal evaluations.
        assert c!=4*sf(2*c*M*f)
        W=s*(8-Q(b*b,f)-r*(1+k//12)**2)-q*q
        if square(W*c*M):
            yield z
        return
    t,B,C=seq(c)[i]
    L=isqrt(B*(t-2)//c)
    r=Q(C,k)
    U=Q(1,6)+r
    s=Q(1,2)-Q(1,f)-r
    cap=isqrt(8*k*C*B//c)
    for y in range(-cap,cap+1):
        x=(2*k*U+Q(c*L*y,B))/C
        if x%2 or (x*x-c*y*y)%8:
            continue
        W=s*(8-Q(b*b,f)-(U*U+Q(c*y*y,B*k*k))/r)-q*q
        if square(W*c*M):
            yield z


def run():
    a=sorted(set(shared_six()))
    assert not any(list(final_tests(z)) for z in a)
    print('Shared negative six',len(a),'records, of which',
          sum(i==0 and k==12 for c,M,i,k,f,b,q in a),
          'at twelve; all others excluded')


if __name__=='__main__':
    run()
