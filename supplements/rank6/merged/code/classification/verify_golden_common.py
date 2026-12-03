"""The two finite exceptional height windows for common short supports."""
from collections import Counter
from functools import reduce
from itertools import product
from math import isqrt
def plus(x,y):return (x[0]+y[0],x[1]+y[1])
def mul(x,y):
    a,b=x;c,d=y
    return a*c+b*d,a*d+b*c+b*d
def conj(x):return (x[0]+x[1],-x[1])
def scale(x,t):return tuple(u*t for u in x)
def dot(x,y):return reduce(plus,(mul(a,b) for a,b in zip(x,y)),(0,0))
def power(x,n):
    y=(1,0)
    for i in range(n):y=mul(y,x)
    return y
def rows(F):
    A,B=F
    bsum=(2*A+B)//5;asum=A-bsum;ab=(B-bsum)//2
    if 5*bsum!=2*A+B or 2*ab!=B-bsum:return
    # The coordinate distribution is 1,1,x,x,y,z.
    for bx in range(-isqrt(bsum//2),isqrt(bsum//2)+1):
        rest=bsum-2*bx*bx
        for by in range(-isqrt(rest),isqrt(rest)+1):
            last=isqrt(rest-by*by)
            if last*last!=rest-by*by:continue
            for bz in {-last,last}:
                for ax in range(-isqrt((asum-2)//2),isqrt((asum-2)//2)+1):
                    arest=asum-2-2*ax*ax
                    for ay in range(-isqrt(arest),isqrt(arest)+1):
                        e=isqrt(arest-ay*ay)
                        if e*e!=arest-ay*ay:continue
                        for az in {-e,e}:
                            if 2*ax*bx+ay*by+az*bz==ab:
                                x=((1,0),(1,0),(ax,bx),(ax,bx),(ay,by),(az,bz))
                                assert dot(x,x)==F and dot(x,[conj(a) for a in x])==(0,0)
                                yield x
def test(h,n):
    u=(1,1);one=(1,0)
    D=scale(mul(plus(one,power(u,h)),plus(one,power(u,n-h))),2)
    J=mul(D,conj(power(u,h)))
    ds=[d for d in rows(D) if all(b>=0 and 2*a+b>=0 for a,b in d)] # d>=|d'|
    cs=list(rows(J))
    ortho=[]
    for d,c in product(ds,cs):
        if dot(d,c)!=(0,0) or dot(d,list(map(conj,c)))!=(0,0):continue
        ortho.append((d,c))
    print(h,n,D,J,len(ds),len(cs),len(ortho))
    return D,J,ortho

def tensor_check():
    from fractions import Fraction
    def inverse(x):
        norm=mul(x,conj(x))[0]
        return tuple(Fraction(v,norm) for v in conj(x))
    def trace(x):
        return 2*x[0]+x[1]
    checked=[]
    for h,n in [(1,7),(2,8)]:
        D,J,candidates=test(h,n)
        counts=Counter()
        for d,c in candidates:
            for sign in (-1,1):
                # The short pair has the form a plus or minus b, or a plus or minus i*b.
                a=(1,-1,0,0,0,0);b=(0,0,1,-1,0,0)
                vals=[]
                for i,j,k in product(range(6),repeat=3):
                    val=Fraction(a[i]*a[j]*a[k]+sign*(a[i]*b[j]*b[k]+b[i]*a[j]*b[k]+b[i]*b[j]*a[k]),2)
                    for row,f in ((d,D),(c,J)):
                        cube=mul(row[i],mul(row[j],row[k]))
                        val+=trace(mul(inverse(f),cube))
                    vals.append(val)
                if all(x.denominator==1 for x in vals):
                    counts['integral']+=1
                    if min(vals)>=0:
                        counts['based']+=1
        checked.append((len(candidates),counts['integral'],counts['based']))
    assert checked==[(18,8,0),(0,0,0)]
    print('Orthogonal frames, integral tensors and nonnegative tensors:',checked)

if __name__=='__main__':
    tensor_check()
