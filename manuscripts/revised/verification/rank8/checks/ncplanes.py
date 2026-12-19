"""Integral complementary character planes in quadratic degree."""
from fractions import Fraction as Q
from collections import Counter
from integral import factors
from math import gcd,isqrt
from functools import lru_cache

from manyorbits import square_part
from ncfour import discriminants
from ncstatic import disc,classes,positions,matrix_entry,divisor_test


def inputs():
    for b in range(5,112):
        for f in range(4,30):
            for g in range(f,10000):
                # exact projection bound
                if b>=41 and f==g==4 and b%4:
                    continue
                A=b*f*g-2*f*g-b*(f+g)
                if 1000*A>531*b*f*g:
                    break
                if A<=0:
                    continue
                m=square_part(f*g)[0]
                if 49*A*A*m>128*(b*f*g)**2:
                    continue
                cs=tuple(disc(b,f,g))
                if cs:
                    yield (b,f,g),cs


def labels(b,f,g,pair):
    w=1+pair
    # Reuse the residue table only in small modulus.
    A=b*f*g-2*f*g-b*(g+f)
    Ls=[]
    for t in range(-isqrt((2*b-4)//w),isqrt((2*b-4)//w)+1):
        j=b*pair
        for L in range((t+j)%2,b,2):
            if 2*L>=t*t+j:
                Ls.append((t,L))
    for p in range(-isqrt((f-1)//w),isqrt((f-1)//w)+1):
        for q in range(-isqrt((g-1)//w),isqrt((g-1)//w)+1):
            if A<4096 and b>10 and not (b>=41 and f==g==4):
                yield from positions(b,f,g,p,q,pair)
                continue
            z=b*A-b*((b-2)*g-b)*p*p-b*((b-2)*f-b)*q*q-2*b*b*p*q
            y=2*b*(g*p+f*q)
            for t,L in Ls:
                x=z-y*t-f*g*t*t-L*A
                if x>0 and isqrt(x)**2==x:
                    yield p,q,t,L,isqrt(x)


def other_inputs():
    for f in range(5,30):
        for h in discriminants(f):
            if 2*f%h:
                continue
            m=square_part(h)[0]
            for b in range(5,112):
                cs=tuple(c for c in disc(b,f,f) if not c%m)
                if cs:
                    yield (b,f,f,h),cs


def other_labels(b,f,h,pair):
    w=1+pair
    A=b*f-2*b-2*f
    def interval(m):
        n=isqrt(m//w)
        return range(-n,n+1)
    for p in interval(2*f-4):
        for q in interval(2*f//h):
            if (p*p-h*q*q)%4:
                continue
            for t in interval(2*b-4):
                j=b*pair
                for L in range((t+j)%2,b,2):
                    if 2*L<t*t+j:
                        continue
                    x=h*(A*((b-L)*f-b*((p*p+h*q*q)//2))-(b*p+f*t)**2)
                    if x>0 and isqrt(x)**2==x:
                        yield p,q,t,L,isqrt(x)


def other_entry(b,f,h,u,v):
    A=b*f-2*b-2*f
    p,q,t,L,r=u
    P,R,T,S,U=v
    z=-b*h*A*(p*P+h*q*R)-2*h*(b*p+f*t)*(b*P+f*T)-2*r*U
    a,d=divmod(z,2*f*h*A)
    if d or a*a>L*S:
        return None
    return a


def moments(u):
    p,q,t,L,y=u
    return (p*p,q*q,t*t,L,y*y,p*q,p*t,q*t,p*y,q*y,t*y)


def complete(b,f,g,h=1):
    if h==1:
        target=(f-1,g-1,2*b-4,4*b-2,b*(b*f*g-2*f*g-b*(g+f)),-1,-2,-2,0,0,0)
        choices=lambda i: labels(b,f,g,i)
        inner=lambda u,v: matrix_entry(b,f,g,u,v)
    else:
        target=(2*f-4,2*f//h,2*b-4,4*b-2,b*f*h*(b*f-2*b-2*f),0,-4,0,0,0,0)
        choices=lambda i: other_labels(b,f,h,i)
        inner=lambda u,v: other_entry(b,f,h,u,v)
    single=sorted(choices(0))
    if not single:
        return
    pair=sorted(choices(1))
    if not pair:
        return
    mom=list(map(moments,single))
    # Nondecreasing indices on the five self-duals. A two-position
    # dictionary replaces the final two loops on larger lists.
    @lru_cache(None)
    def compatible(i,j):
        return inner(single[i],single[j]) is not None

    tails={}
    large=len(single)>40 and b>=11
    if large:
        for i,m in enumerate(mom):
            for j in range(i,len(mom)):
                if compatible(i,j):
                    key=tuple(x+y for x,y in zip(m,mom[j]))
                    tails.setdefault(key,[]).append((i,j))

    def vectors(i0,remaining,opts,first,prev):
        if i0==2 and large:
            for i,j in tails.get(remaining,()):
                if i in opts and j in opts:
                    yield prev+(single[i],single[j],first)
            return
        pp,qq,tt,ll,yy,pq,pt,qt,py,qy,ty=remaining
        if (min(pp,qq,tt,ll,yy)<0 or pq*pq>pp*qq or pt*pt>pp*tt or qt*qt>qq*tt
                or py*py>pp*yy or qy*qy>qq*yy or ty*ty>tt*yy):
            return
        for k,i in enumerate(opts):
            if i0==1:
                if mom[i]==remaining:
                    yield prev+(single[i],first)
                continue
            p,q,t,L,r=single[i]
            if p*p>pp or q*q>qq or t*t>tt or r*r>yy or L>ll:
                continue
            u=tuple(x-y for x,y in zip(remaining,mom[i]))
            if large and i0==3 and u not in tails:
                continue
            new=tuple(j for j in opts[k:] if compatible(i,j))
            if new:
                yield from vectors(i0-1,u,new,first,prev+(single[i],))
    for d in pair:
        opts=tuple(i for i,e in enumerate(single) if inner(e,d) is not None)
        rem=tuple(x-2*y for x,y in zip(target,moments(d)))
        yield from vectors(5,rem,opts,d,())


def field(s,W,c):
    r=W/s
    d=square_part(int(c*r.numerator*r.denominator))[0]
    if c in (5,8,12) and d not in (1,{5:5,8:2,12:6}[c]):
        return False
    for p,n in factors(r.numerator):
        if p>2 and pow(d,(p-1)//2,p)!=1:
            return False
    return True


def survey(other=False):
    count=Counter()
    out=[]
    spectra=other_inputs() if other else inputs()
    for spec,cs in spectra:
        count['spectra']+=1
        b,f,g=spec[:3]
        h=spec[3] if other else 1
        for u in complete(*spec):
            count['planes']+=1
            cl=classes(b,f,g,u,h)
            if not cl:
                continue
            count['integral']+=1
            (k0,M),s,w,W,a=cl
            k=k0 or M
            odd=any(t%2 for p,q,t,L,y in u)
            pu=odd and (f%2 or g%2)
            for c in cs:
                bound=1 if pu else gcd(c,2)
                if c*k*k*W*s*s>bound*(k*k*W+4*s) or not field(s,W,c):
                    continue
                count['fields']+=1
                out.append(((*spec,c),u,cl,odd))
    return count,out


def finish(out,other):
    counts=Counter()
    seen=set()
    large=Counter()
    for spec,u,cl,odd in out:
        assert odd
        (r,M),s,w,W,a=cl
        k=r or M
        norm=(k*k*W+4*s)/s**3
        b,f,g=spec[:3]
        c=spec[-1]
        if other:
            assert spec[3]==5 and c==5
            if b in (6,5):
                assert (f,b) in ((10,6),(15,5))
                assert (s,W,k)==(Q(7,15),21,1)
                assert any(i==1 and j==Q(-4,7) for i,j in zip(w,a))
            else:
                assert (b,f)==(11,5) and norm>300**2
            counts[b,f,g,c]+=1
        elif b==5:
            assert c==5 and ((f==4 and 1620<=g) or (f==6 and 5070<=g))
            assert norm>1000**2
            large[b,f,c]+=1
        elif b==7:
            assert c==8 and norm>=300**2
            if s<=Q(2,5):
                assert (f,g)==(4,8)
                assert not divisor_test(s,W,w,a,k,M)
            large[b,f,c]+=1
        elif (b,f,g)==(8,4,4):
            assert W==16 and M==4
            if c==17:
                assert k==1
                # The simple of the dual pair separates the rows.
                if u[-1][0]:
                    u=tuple((q,p,t,L,y) for p,q,t,L,y in u)
                seen.add((tuple(sorted(u[:-1])),u[-1]))
            counts[b,f,g,c]+=1
        elif b==8:
            assert f==4 and g>=196 and c==8 and norm>=300**2
            large[b,f,c]+=1
        else:
            assert (b,f,g,c) in ((11,4,5,5),(15,4,8,8),(44,4,4,5),(56,4,4,8))
            if b==44:
                assert W==55 and s==Q(5,11)
            else:
                assert norm>=300**2
            counts[b,f,g,c]+=1
    print('  Large groups (b,f,c), plane counts:',sorted(large.items()))
    print('  Other (b,f,g,c), plane counts:',sorted(counts.items()))
    if not other:
        print('  At 17 (two integral rows):',sorted(seen))
        assert seen=={(((-1,0,1,5,4),(-1,0,1,5,4),
                        (0,0,-2,4,8),(0,0,2,4,8),(1,-1,0,2,8)),
                       (0,1,-1,5,4))}


def run():
    for other in (False,True):
        cnt,out=survey(other)
        print('  Two real rows, conjugate =' ,other,dict(cnt))
        finish(out,other)


if __name__=='__main__':
    run()
