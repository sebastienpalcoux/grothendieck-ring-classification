"""Four free pairs, rational supplementary lengths in degree two."""
from math import gcd,lcm,isqrt
from itertools import combinations, combinations_with_replacement
from functools import cache
from fractions import Fraction as Q
from collections import Counter
from twoeight import square
from twosign import fundamental
import twosign as U


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


@cache
def sphere(n):
    v=[]
    for a in range(-isqrt(n),isqrt(n)+1):
        m=isqrt(n-a*a)
        for b in range(-m,m+1):
            h=n-a*a-b*b
            if square(h):
                for z in sorted({isqrt(h),-isqrt(h)}):
                    v.append((a,b,z))
    return tuple(v)


@cache
def planes(f,b,d):
    out=[]
    if d==1:
        R=sphere(f-1)
        S=sphere(b-1)
    else:
        if 2*b%abs(d):
            return ()
        R=sphere(2*f-4)
        S=sphere(2*b//abs(d))
    s=1-Q(1,f)-Q(1,b)
    for x in R:
        if x!=tuple(sorted(x)) or min(x)>=0:
            continue
        for y in S:
            if dot(x,y)!=-(d==1):
                continue
            if d==1:
                if min(y)>=0:
                    continue
                H=tuple(-(Q(u,f)+Q(v,b))/s for u,v in zip(x,y))
            else:
                if any((a+d*z)%2 for a,z in zip(x,y)):
                    continue
                H=tuple(-Q(u,f)/s for u in x)
            v=tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))
            if min(v)<0<max(v) or not any(v):
                continue
            v=tuple(abs(z)//gcd(*v) for z in v)
            if any(not z and (a<=1 or a%1) for z,a in zip(v,H)):
                continue
            B=dot(v,v)
            D=B/s
            if D%1 or f*b%D:
                continue
            assert any(z*a for z,a in zip(v,H))
            out.append((x,y,H,v,B,int(D)))
    return tuple(out)


def triples(f,b,d,x,y):
    for i,j,k in combinations_with_replacement(range(3),3):
        if d==1:
            z=Q(x[i]*x[j]*x[k],f)+Q(y[i]*y[j]*y[k],b)
        else:
            z=Q(x[i]*x[j]*x[k]+d*(x[i]*y[j]*y[k]+
                         y[i]*x[j]*y[k]+y[i]*y[j]*x[k]),4*f)
        yield i,j,k,z


def root(z):
    if z%1 or z<0 or not square(int(z)):
        return None
    return isqrt(int(z))


def make(c,n,f,b,d,T,R,x,y,H,v,B,D,counts):
    s=1-Q(1,f)-Q(1,b)
    r=root(Q(T-2,D))
    if not r or r>(4*D**2+6)*f*b:
        return
    a=tuple(2*l+r*j/s for l,j in zip(H,v))
    h=root(Q(T+2,c*D)/s**2)
    if h is None or any(t%1 or t<0 for t in a):
        return
    a=tuple(map(int,a))
    z=tuple(j*h for j in v)
    if min(z[i] or a[i]-2 for i in range(3))<=0:
        return
    N=4*(T+2)/s**2
    for t,j in zip(a,z):
        m=Q(t*t-c*j*j,4)
        if m%1 or not m or N%m:
            return
        # Exclude a nonpositive or invertible dimension.
        if t<=2 and c*j*j<=(2-t)**2:
            return
        # D_global/d_i=(T+2+R sqrt(c))(t-j sqrt(c))/(2s m)
        if ((T+2)*t-c*R*j)%(s*m) or (R*t-(T+2)*j)%(s*m):
            return
    counts['norms']+=1
    values=[]
    for i,j,k,w in triples(f,b,d,x,y):
        p=a[i]*a[j]+c*z[i]*z[j]
        q=z[i]*a[j]+a[i]*z[j]
        # Unit coefficient of a triple
        t=(p*a[k]+c*q*z[k])-Q(c*R,T+2)*(q*a[k]+p*z[k])
        v0=w+s*t/8
        if v0%1 or v0<0:
            return
        values.append(int(v0))
    counts['tables']+=1
    yield c,n,f,b,d,a,z,tuple(values)


def signedfields(m):
    for d in range(-m,m+1):
        if d==0:
            continue
        if d==1:
            yield 1
            continue
        k=d//4 if d%4==0 else d
        if d%4==1 or d%4==0 and k%4 in (2,3):
            if all(k%(p*p) for p in range(2,isqrt(abs(k))+1)):
                yield d


def tables(counts):
    for c in range(5,65):
        if not fundamental(c):
            continue
        y=1
        while not square(c*y*y+4):
            y+=1
        U.init(c,isqrt(c*y*y+4))
        for f in range(3,21):
            for b in range(f,400):
                L=lcm(f,b)
                s=1-Q(1,f)-Q(1,b)
                if s*s>Q(4,c)+Q(4,L*L):
                    continue
                for n,T in enumerate(U.T):
                    if not n or T>10**40:
                        continue
                    C=U.C[n]
                    if (T-2)%L or C%(L*s) or c*s*s*(T-2)>4*(T+2):
                        continue
                    R=isqrt((T*T-4)//c)
                    assert c*R*R==T*T-4
                    for d in signedfields(f) if f==b else [1]:
                        if not square(f*b*c*U.B[n]*abs(d)):
                            continue
                        counts['lengths']+=1
                        for P in planes(f,b,d):
                            counts['planes']+=1
                            yield from make(c,n,f,b,d,T,R,*P,counts)



def tensor(t):
    a,b,c,d,e,f,g,h,i,j=t
    return [(a,b,c),(d,g,h),(f,i,j)],[(b,d,e),(c,e,f),(e,h,i)]


def assoc(t):
    r,l=tensor(t)
    for h,(i,j) in enumerate(combinations(range(3),2)):
        if 1+dot(r[i],r[j])!=dot(l[h],l[h]):
            return False
        if dot(r[h],l[2-h])!=dot(l[i],l[j]):
            return False
    return True


def second(t):
    # Trace of the square of the regular Casimir.
    r,l=tensor(t)
    m=[sum(x) for x in zip(*r)]
    return (16+2*dot(m,m)+sum((4+dot(w,m))**2 for w in r)
            +2*sum(dot(w,m)**2 for w in l))


def negative(row,budget,t=()):
    if not row:
        if budget==0 and assoc(t):
            yield t
        return
    i=len(t)
    weight=(1,3,3,3,6,3,1,3,3,1)[i]
    x=row[0]
    for y in range(x%2 if i in (1,2,3) else -x,x+1,2):
        if weight*y*y<=budget:
            yield from negative(row[1:],budget-weight*y*y,t+(y,))


def complements():
    # Each moving pair m P_3 has trace 10m and norm 5m^2.
    for k in (0,1,2):
        for H in combinations_with_replacement([2,3,5,6,10,15,30],4-2*k):
            for M in combinations_with_replacement([3,6],k):
                if sum(x%2 for x in H)+2*sum(m%2 for m in M)!=2:
                    continue
                if sum(Q(1,x) for x in H)+sum(Q(2,m) for m in M)!=1:
                    continue
                yield H,M


def run():
    counts=Counter()
    rows=set(tables(counts))
    print('Free quadratic rational complement',dict(counts),len(rows))
    for z in sorted(rows):
        print(z)
    assert len(rows)==10
    big,=[r[-1] for r in rows if r[:3]==(5,6,5)]
    for H,M in complements():
        a=sum(H)+10*sum(M)
        b=dot(H,H)+90*dot(M,M)
        tensors=list(negative(big,a-10))
        survivors=[t for t in tensors if second(t)==b]
        print('Negative',H,M,len(tensors),survivors)
        if survivors:
            assert (H,M) in [((2,5,5,10),()),((),(3,6))]


if __name__=='__main__':
    run()
