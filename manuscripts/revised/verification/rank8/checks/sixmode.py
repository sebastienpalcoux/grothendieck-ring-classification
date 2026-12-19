"""The quadratic mode on two positive sextic columns."""
from fractions import Fraction as F
from math import isqrt, ceil
from sixrat import factors
from sixpositive import up, tests, passes


def parameters(d,b,w0,G,limit=None):
    for r in range(1,limit or G):
        j = isqrt(r*(r+4)//d)
        if d*j*j!=r*(r+4):
            continue
        C = max(i for i in range(1,isqrt(r+4)+1) if (r+4)%(i*i)==0)
        B = (r+4)//(C*C)
        assert B%2
        for k in range(3*C,ceil(C/w0)):
            m,n = B*k*C,B*k*k
            if n<36 or m%d or n%d or j*k%C or 3*d*r>n:
                continue
            if G and (m>=2*G or (2*G-m)**2<=r*n):
                continue
            w,e = F(C,k),F(j*k//C,n)
            assert d*e*e==F(r,n)
            # If Frobenius squared has no fixed dimension position,
            # an unramified pair of valuation one is a block.
            if any(i==1 and (d*b)%l and C%l and
                   (l%9 not in (1,8) if b==9 else pow(l,(b-1)//3,b)!=1)
                   for l,i in factors(k).items()):
                continue
            yield r,k,m,n,w,e


def dyadic(d,b,k,w,e,T,z):
    # e,z are the differences divided by sqrt(d).
    if k%2:
        return T==w and z==-e
    if k%4==2 and T!=w:
        return False
    # Two distinct residue characters.
    h = d*(e+z)**2
    if d*h<=F(9,64) and 2-w-T<=up(h)+tests(d,b)[2][3]:
        return True
    return False


def columns(d,b,w0,G,limit=None):
    L = tests(d,b)[1][3]
    for r,k,m,n,w,e in parameters(d,b,w0,G,limit):
        s = 1-w
        T0 = min(2*w,2*s-1,s-F(1,4),2+s-3*(s*s+3*w*w+3*d*e*e))
        if T0<0:
            continue
        p,q = isqrt(8*m),isqrt(8*(m//d))
        for c in range(-q+(-q-m//d)%2,q+1,2):
            lo = max(-p,ceil(-d*c*e/w))
            hi = min(p,(2*T0-d*c*e)//w)
            for a in range(lo+(lo-m)%2,hi+1,2):
                if (a-d*c)%2:
                    continue
                T,z = (a*w+d*c*e)/2,(a*e+c*w)/2
                Q = 1-T
                if Q*Q/s+(a*T+d*c*z)/2>8:
                    continue
                if T==2*w and w.denominator & (w.denominator-1):
                    continue
                # Conjugate rows with identical dyadic residue.
                common = (k%2==0 and r%2==0 and m%4==0 and
                          (2*a-m)%8==0 and (2*c-m//d)%8==0
                          and (k%8==0 or T==w))
                if not common and not dyadic(d,b,k,w,e,T,z):
                    continue
                if 3*d*d*z*z>1 or 3*d*d*(2*e-z)**2>9 or not passes(d,b,s,Q,e,z):
                    continue
                loss = d*d*(2*e-z)**2/3
                if loss>2 or d*max(0,2*s+Q-L)**2>(2-loss)**2:
                    continue
                yield r,k,a,c,m,n,w,e,T,z


def nine():
    for a,b in [(1,1),(F(-1,2),1),(0,-1),(0,0)]:
        for c,t in [(1,1),(F(-1,3),1),(0,F(-1,2)),(0,0)]:
            for u in (-1,1):
                p,y,z = u*a*c,-u*b*c,-u*a*t
                assert (8*p-y+3)**2<=12*(13+18*p+9*y+10*z)
    x,y,h,L = tests(5,9)[1]
    assert 3-L-up(4*h/3)>F(2369,100000)>F(4,60000)+2*up(F(8,60000))
    out = []
    count = 0
    for r,k,a,c,m,n,w,e,T,z in columns(5,9,F(101,1000),60000):
        count += 1
        R = min(w+T/2,5*w-2*T)
        if n%3 or (k%9 and w<F(5,24)):
            R = w
        gain = 25*(4*e-z/2)**2/up(5)
        lower = (F(13694,1000)-18*w-9*T-10*R+gain)/60
        if lower>F(143,1000) and 2-w-T>=F(152,100):
            continue
        assert 2-w-T>=F(152,100)
        out.append((r,k,a,c,m,int(10000*lower)))
    print("Conductors 5 and 9, irrational",count,out)


def run():
    nine()


if __name__=="__main__":
    run()
