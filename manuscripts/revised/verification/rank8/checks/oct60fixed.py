"""The fixed mode of conductor fifteen at dyadic index sixteen."""
from pathlib import Path
import os
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory

import oct60gain
from oct60base import mul, units, r, phi, Y, pi, poly, value, signature, roots

source=Path(__file__).resolve()
identity=(1,0,0,0,0,0,0,0)
radical=(-5,)+tuple(2*v for v in phi[1:])

def inputs():
    intervals=list(roots())
    mask=signature(radical,intervals)
    data=[]
    for i in range(512):
        if not i&128:
            continue
        a=identity
        for j,u in enumerate(units+(r,Y)):
            if j!=7 and i>>j&1:
                a=mul(a,u)
        b=(1,)
        for _ in range(40):
            b=tuple(t%3 for t in mul(b,a,(-1,0,1,0,1)))
        if b!=(2,0,0,0):
            continue
        a=mul(a,r)
        for e in (0,1):
            signs=signature(mul(a,pi) if e else a,intervals)
            if all(signs&m and (255^signs)&m for m in (mask,255^mask)):
                data.append((e,i)+a)
    return (oct60gain.inputs()+str(len(data))+'\n'
            +''.join(' '.join(map(str,row))+'\n' for row in data))

def rank(rows,l):
    basis={}
    for row in rows:
        a=[u%l for u in row]
        for i in range(len(a)):
            u=a[i]
            if u:
                if i not in basis:
                    basis[i]=[(v*pow(u,-1,l))%l for v in a]
                    break
                a=[(v-u*w)%l for v,w in zip(a,basis[i])]
    return len(basis)


def unit_index():
    for p in (3,5):
        rows=[]
        for l in (61,181):
            roots1=[x for x in range(l) if not value(poly,x)%l]
            assert len(roots1)==8
            w=next(z for z in range(2,l) if pow(z,p,l)==1)
            powers={pow(w,i,l):i for i in range(p)}
            rows.extend(tuple(powers[pow(value(u,x),(l-1)//p,l)]
                              for u in units) for x in roots1)
        assert rank(rows,p)==7


def power(a,n,l,f=poly):
    t=(1,)
    while n:
        if n&1:
            t=tuple(v%l for v in mul(t,a,f))
        a=tuple(v%l for v in mul(a,a,f))
        n//=2
    return t


def theta_matrix():
    x=(0,1,0,0,0,0,0,0)
    u,v=(2,)+(0,)*7,x
    for j in range(2,12):
        u,v=v,tuple(a-b for a,b in zip(mul(v,x),u))
    out=[identity]
    for j in range(7):
        out.append(mul(out[-1],v))
    return out


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def sieve():
    # Residual signless classes 504,505 differ by phi.
    h=identity
    for u in units[3:]+(Y,):
        h=mul(h,u)
    z=mul(h,r)
    e=tuple(tuple(int(i==j) for i in range(8)) for j in range(8))
    theta=theta_matrix()
    def relative(a):
        return tuple(sum(a[j]*(e[j][i]+theta[j][i])*2 for j in (0,2,4,6))
                     for i in range(8))
    def forms(l,n):
        def column(a):
            t=relative(mul(z,a))
            if l==5:
                t=mul(t,radical)
            d=l if l in (3,5) else 1
            assert all(v%d==0 for v in t)
            assert t==tuple((t[0]+2*t[6])*u+t[6]*v for u,v in zip(identity,phi))
            return t[0]//d%l,t[6]//d%l
        w=list(zip(*(column(a) for a in e)))
        # Multiplication by the given powers preserves the kernel.
        for u in units[1:]:
            x=power(u,2*n,l)
            a=list(zip(*(column(mul(x,b)) for b in e)))
            assert rank(w+a,l)==rank(w,l)==2
        return w

    M={l:forms(l,n) for l,n in ((3,15),(5,15),(61,30),(11,60))}
    f=(-1,0,1,0,1)
    for u in units[1:]:
        assert power(u,30,2)==identity
        assert power(u,30*16,3,f)==(1,0,0,0)
    def tables(l,n,d):
        # Products with exponents 0, d, ..., (n-1)d.
        out=[identity]
        for u in units[1:]:
            options=[power(u,2*d*i,l) if i else identity for i in range(n)]
            out=[tuple(t%l for t in mul(a,b)) for a in out for b in options]
        return out
    def half(which):
        out=[identity]
        for u in which:
            options=[power(u,2*i,30) if i else identity for i in range(15)]
            out=[tuple(t%30 for t in mul(a,b)) for a in out for b in options]
        return out
    def shifted(w,a,l):
        return tuple(dot(w,mul(a,b))%l for b in e)
    # The condition on the residue at three selects pairs of triples.
    left=half(units[1:4])
    right=half(units[4:])
    by_tag={}
    for j,b in enumerate(right):
        by_tag.setdefault(power(b,16,3,f),[]).append((j,b))
    labels=[]
    norm=0
    for i,a in enumerate(left):
        tag=power(mul(h,a),64,3,f)
        u,v=(shifted(w,a,3) for w in M[3])
        g,k=(shifted(w,a,5) for w in M[5])
        def fast(x,y):
            return (x[0]*y[0]+x[1]*y[1]+x[2]*y[2]+x[3]*y[3]+
                    x[4]*y[4]+x[5]*y[5]+x[6]*y[6]+x[7]*y[7])
        for j,b in by_tag[tag]:
            if fast(u,b)%3 or fast(v,b)%3 or fast(g,b)%5 or fast(k,b)%5:
                continue
            norm+=1
            w=mul(z,mul(a,b))
            if all(not ((w[q]+dot(w,c))%2) for q,c in enumerate(zip(*theta))):
                continue
            labels.append(i*len(right)+j)
    assert (norm,len(labels))==(10125,6480)
    def lift(keys,l,n):
        out=[]
        a,b=M[l]
        shifts=[(shifted(a,v,l),shifted(b,v,l)) for v in tables(l,2,n)]
        tbl=[[power(u,2*i,l) if i else identity for i in range(n)]
             for u in reversed(units[1:])]
        for code in keys:
            x=identity
            idx=0
            for i,T in enumerate(tbl):
                j=code%n
                idx+=j*(2*n)**i
                x=tuple(t%l for t in mul(x,T[j]))
                code//=n
            for i,(a,b) in enumerate(shifts):
                if not (dot(a,x)%l or dot(b,x)%l):
                    out.append(idx+sum(n*(2*n)**j for j in range(6) if i>>j&1))
        return out
    keys=lift(labels,61,15)
    assert len(keys)==64 and not lift(keys,11,30)


def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    unit_index()
    sieve()
    with TemporaryDirectory() as folder:
        binary=Path(folder)/'oct60fixed'
        execute([os.environ.get('CXX','c++'), '-O3', '-std=c++17',
                 str(source.with_suffix('.cc')), '-o', str(binary)], check=True)
        answer=execute([str(binary)], input=inputs(), text=True, stdout=PIPE, check=True)
    counts=[tuple(map(int,line.split())) for line in answer.stdout.splitlines()]
    assert counts==[(200,384000,384000), (39,43,47,57,63,65,73,74),
                    (379,75,19328), (69,6,0,0), (2,6,0,0)]
    print('Conductor 60, h=16, class 1791. The mode at fifteen is not fixed at two.')
    print('Eight more orders excluded, leaving 67.')

if __name__=='__main__':
    run()
