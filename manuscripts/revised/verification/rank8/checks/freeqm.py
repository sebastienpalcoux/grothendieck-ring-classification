"""Two moving pairs in the free quotient at discriminant five."""
from math import isqrt, gcd
from fractions import Fraction as Q
from collections import Counter
from itertools import combinations_with_replacement
from freeqa import sphere, root, dot
import twosign as U


def cost(s,i,n):
    return 5*(s*s*Q(U.T[n]-2,U.T[n]+2)
              +(1-s)**2*Q(U.T[i]-2,U.T[i]+2))


def planes(counts):
    T,B,C=U.T,U.B,U.C
    for i in range(1,8):
        for l in range(C[i]+1,16*C[i]+1):
            a=l-C[i]
            s=Q(a,l)
            if l%U.step[i] or cost(s,i,i+2)>4:
                continue
            counts['scales']+=1
            M=l*B[i]*C[i]
            R=isqrt(l*l*B[i]*(T[i]-2)//5)
            assert R*R*5==l*l*B[i]*(T[i]-2)
            for z in sphere(M//5):
                if z!=tuple(sorted(z)) or not min(z)<0<max(z):
                    continue
                for x in sphere(M-4):
                    if dot(x,z)!=R or any((u-w)%2 for u,w in zip(x,z)):
                        continue
                    counts['rows']+=1
                    v=tuple(x[j-2]*z[j-1]-x[j-1]*z[j-2] for j in range(3))
                    if min(v)<0<max(v):
                        continue
                    counts['positive']+=1
                    D=dot(v,v)
                    assert D*5==4*B[i]*l*a
                    y=tuple(Q(2*a*(R*r-M//5*t),D) for r,t in zip(z,x))
                    b=1 if i%2 else 5
                    h=root(a*a/s/(b*D)*gcd(*v)**2)
                    if not h or any(t%1 for t in y):
                        continue
                    v=tuple(abs(j)*h//gcd(*v) for j in v)
                    y=tuple(map(int,y))
                    if any(not r and (t<=a or t%a) for r,t in zip(v,y)):
                        continue
                    assert any(r*p for r,p in zip(v,y))
                    counts['planes']+=1
                    yield i,l,a,b,x,z,v,y


def triples(p,q,n,s):
    # Trace of a triple divided by its length.
    T=U.T[n]
    R=isqrt((T**2-4)//5)
    for i,j,k in combinations_with_replacement(range(3),3):
        h=p[i]*p[j]+5*q[i]*q[j]
        t=p[i]*q[j]+p[j]*q[i]
        yield s*((h*p[k]+5*t*q[k])-Q(5*R,T+2)*(t*p[k]+h*q[k]))/8


def tables(i,l,a,b,x,z,v,y,counts):
    T,B,C=U.T,U.B,U.C
    for n in range(i+2,101,2):
        if C[n]%a:
            continue
        k=C[n]//a*l
        s=Q(a,l)
        if cost(s,i,n)>4:
            continue
        an=isqrt(b*(T[n]-2))
        bn=isqrt(b*(T[n]+2)//5)
        assert an*an==b*(T[n]-2) and bn*bn*5==b*(T[n]+2)
        p=tuple(Q(2*P+Z*an,a) for P,Z in zip(y,v))
        q=tuple(Q(Z*bn,a) for Z in v)
        if any(r%1 or t%1 or (r-t)%2 or r<0 or
               (r<=2 and 5*t*t<=(2-r)**2) for r,t in zip(p,q)):
            continue
        counts['dimensions']+=1
        p=tuple(map(int,p))
        q=tuple(map(int,q))
        R=isqrt((T[n]**2-4)//5)
        for r,t in zip(p,q):
            m=(r*r-5*t*t)//4
            if not m or (4*k*k*B[n])%m:
                break
            d,e=Q((T[n]+2)*r-5*R*t,s*m),Q(R*r-(T[n]+2)*t,s*m)
            if d%1 or e%1 or (d-e)%2:
                break
        else:
            counts['divisibility']+=1
            E=tuple(r+t for r,t in zip(triples(p,q,n,s),triples(x,z,i,1-s)))
            if any(t%1 or t<0 for t in E):
                continue
            counts['tables']+=1
            yield i,l,n,k,p,q,tuple(map(int,E))


def run():
    U.init(5,3)
    assert len(U.T)>100
    counts=Counter()
    output=set()
    for data in planes(counts):
        output.update(tables(*data,counts))
    print('Two moving pairs in the free quotient',dict(counts),len(output))
    assert len(output)==6
    for row in sorted(output):
        print(row)
        E=row[-1]
        assert (E[0] and E[1]==E[2]==0 or E[6] and E[3]==E[7]==0
                or E[9] and E[5]==E[8]==0)


if __name__=='__main__':
    run()
