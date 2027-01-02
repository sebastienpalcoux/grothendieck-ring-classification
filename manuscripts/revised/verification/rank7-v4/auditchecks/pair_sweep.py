"""Independent checks on the arithmetic boundary in Section 15.
Only the coarse tuples are inputs from q_two. For comparison we also
run two.mixed_heights and two.rows, after building our own answers.
The rows are found by a six-slot recursion in *integer* H=B*a coordinates.
An optional argument specifies the package root.
"""
import sys, json
from math import isqrt,gcd,lcm,prod
from fractions import Fraction as Q
from pathlib import Path
from collections import Counter
from functools import cache
from hashlib import sha256
if not __debug__: raise RuntimeError("Enable assertions")
BASE=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent
sys.path.insert(0,str(BASE/'checks'))
import two as target
old=target.old
NUM=Counter()
# Integral ranks 1-4 by the classification and 5-6 from independent data files.
LOW={1,2,3,4,6,10,12}
for rank in (5,6):
    for row in json.loads((BASE/'inputs'/('rank%d.json'%rank)).read_text()):
        p=row['simple_dimension_polynomials']
        if all(len(x)==rank-4 for x in p):
            LOW.add(sum(x[0 if rank==5 else 1]**2 for x in p))
assert LOW==target.LOWER
def prime_parts(n):
    p=2
    while p*p<=n:
        if n%p==0:
            t=0
            while n%p==0:n//=p;t+=1
            yield p,t
        p=3 if p==2 else p+2
    if n>1:yield n,1
def sf(n):return prod(p for p,e in prime_parts(n) if e%2)
def nu2(x):
    assert x
    return (x&-x).bit_length()-1
def issquare(x):return x>=0 and isqrt(x)**2==x
@cache
def pells(c):
    # Direct minimal x>2 with x^2-c*y^2=4.
    x=3
    while (x*x-4)%c or not issquare((x*x-4)//c):x+=1
    assert x<100000
    return x,sf(x+2)
@cache
def TC(c,n):
    x,b=pells(c)
    if n==0:return 2,2,1
    if n==1:t=x
    else:t=x*TC(c,n-1)[0]-TC(c,n-2)[0]
    B=b if n%2 else 1
    C=isqrt((t+2)//B)
    assert B*C*C==t+2
    return t,C,B
def records():
    for F in old.conductors():
        for fs,fac,b in old.statics(F):
            if F.c==8 and fs in ((4,8,8),(5,5,10)):continue
            if not old.static_options(F.c,fs,fac):continue
            for m,k,e,M,s in old.coarse(F,fs,fac,b):
                yield F,fs,fac,m,k,e,M,s

def sweep(F,fs,fac,m,k,e,M,s):
    c=F.c
    g=fs[1]
    xx,b=pells(c)
    T,C,B=TC(c,m)
    disc=prod(abs(d) for _,d,_ in fac)
    # Recover the parity and the divisibility condition
    val=sf(prod(fs)*disc*B)
    assert val in (1,b) and (val==b)==bool(e)
    E=b if e else 1
    J=prod(p**((u-int(E%p==0)+1)//2) for p,u in prime_parts(c))
    assert M==lcm(*fs,k*B//gcd(B,E),J)
    assert s==1-sum(Q(1,f) for f in fs)-Q(C,k)
    L=lcm(*fs,k*B)
    r=prod(fs)*k*k*B
    assert r%(c*disc)==0
    R=r//c
    U=gcd(L**2,R)
    top=2+U**5
    # No residue shortcuts. Test the original coefficient of W^2 and W^3
    # by the two reciprocal-weighted power sums.
    i,j=s.numerator,s.denominator
    nn=[]
    n=m
    while True:
        n+=1
        t,d,v=TC(c,n)
        if t>top:break
        NUM['indices_seen']+=1
        if v!=E or U%j:continue
        if d*j%(i*M):continue
        if (i*(t-2)*k+C*(T-2)*j)%(k*j):continue
        if (i*(t*t-t-2)*k+C*(T*T-T-2)*j)%(k*j):continue
        if c*(s*s*Q(t-2,t+2)+Q(C*C,k*k)*Q(T-2,T+2))>1:continue
        # Do the local checks using k_D directly.
        kd=d*j//i
        if g==4 and xx%2==1 and n%3!=0:continue
        if c==5:
            if M%2==0 and n%3 and not (k%2==0 and m%3):continue
            if k%2==0 and m%3 and nu2(kd)!=nu2(k): continue
        nn.append(n)
    comp=list(target.mixed_heights(F,fs,m,k,e,M,s))
    assert nn==comp,(c,fs,m,k,M,s,nn,comp)
    return nn,L,R//disc

def divs(n):
    z=[1]
    for p,e in prime_parts(n):z=[a*p**j for a in z for j in range(e+1)]
    return z

def solutions(s,B,Delta,L,w,P,positive=True):
    # H_i=B*a_i. 2H_i + w*v_i = B*Tr(d_i).
    cand=[]
    for v in range(isqrt(B)+1):
        up=isqrt((Delta-B)*(B-v*v))
        if w is not None:
            lo=(v*w-2*up+B-1)//B
            hi=(v*w+2*up)//B
            tryh=[(B*k-v*w)//2 for k in range(lo,hi+1) if (B*k-v*w)%2==0]
        elif v:tryh=[0]
        else:tryh=[k*B for k in range(1,up//B+1) if Delta%(B*k)==0]
        for h in tryh:
            if v==0 and (h<B or h%B):continue
            if (L*h)%Delta:continue
            if (h*h+Delta*v*v)%B:continue
            G=(h*h+Delta*v*v)//B
            if L*G%Delta:continue
            if w is not None:
                tr=(2*h+v*w)//B
                m,t=divmod(h*h+w*h*v-Delta*v*v,B*B)
                if t or not m:continue
                if positive and (G*G%m or P%m or (h*(P//m))%Delta):continue
                if tr<2 and m>tr-1:continue
            cand.append((v,h))
    def same(x,y):
        v,h=x
        z,k=y
        return (v*k-z*h)%B==0 and (L*(h*k+Delta*v*z))%(B*Delta)==0
    cand.sort(key=lambda x:(-x[0],x[1]))
    def rec(rem,r1,r2,r3,vec,S):
        if not rem:
            if r1 or r2 or r3 or gcd(*(v for v,h in vec))!=1:return
            if w is not None and all(h*v==0 for v,h in vec):return
            yield tuple(sorted(vec))
            return
        for i,x in enumerate(S):
            v,h=x
            if v*v*rem<r1:break
            a,b,d=r1-v*v,r2-h*h,r3-v*h
            if a<0 or b<0 or a*b<d*d:continue
            if rem==1 and (a or b or d):continue
            if rem==3 and not issquare(a*b-d*d):continue  # two rows left
            yield from rec(rem-1,a,b,d,vec+[x],[z for z in S[i:] if same(x,z)])
    yield from rec(6,B,B*(Delta-B),0,[],cand)

def direct(c,s,L,R,nn,disjoint):
    out=set()
    for D in divs(gcd(R,L*L)):
        if D%s.denominator or not issquare(R//D):continue
        B=int(D*s)
        for n in nn:
            T=TC(c,n)[0]
            # (T+2)/(scB) = (T+2)*Delta/(cB^2).
            if not issquare((T-2)*D):continue
            q,r=divmod((T+2)*D,c*B*B)
            if r or not issquare(q):continue
            w=isqrt((T-2)*D)
            P=(T+2)*D*D//(B*B)
            for z in solutions(s,B,D,L,w,P):
                out.add((n,B,z))
        if disjoint and s.numerator==1 and s.denominator%B==0:
            for z in solutions(s,B,D,L,None,None):
                out.add((None,B,z))
    return out

def main():
    digest=sha256()
    for F,fs,fac,m,k,e,M,s in records():
        NUM['records']+=1
        nn,L,R=sweep(F,fs,fac,m,k,e,M,s)
        NUM['mixed']+=len(nn)
        if nn: NUM['max_n']=max(NUM['max_n'],max(nn))
        if not nn and s.numerator!=1:continue
        if 1/s in LOW or nn:NUM['union']+=1
        a=direct(F.c,s,L,R,nn,True)
        if s.numerator==1 and s.denominator not in LOW:
            NUM['enlarged_disjoint_records']+=1
            NUM['enlarged_extra_rows']+=sum(z[0] is None for z in a)
            a={z for z in a if z[0] is not None}
        reported=[]
        for n,t,h,v in target.rows(F,fs,fac,m,k,s,nn,Counter()):
            B=sum(u*u for u in v)
            assert all((x*B).denominator==1 for x in h)
            reported.append((n,B,tuple(sorted(zip(v[1:],(int(x*B) for x in h[1:]))))))
        assert len(reported)==len(a) and set(reported)==a,(F.c,fs,fac,m,k,s,a^set(reported))
        for n,B,z in sorted(a,key=str):
            digest.update((repr((F.c,fs,fac,m,k,s.numerator,s.denominator,n,B,z))+'\n').encode())
            NUM['overlap' if n is not None else 'disjoint']+=1
    assert NUM['enlarged_disjoint_records']==20 and NUM['enlarged_extra_rows']==0
    print('Independent quadratic scan',dict(NUM))
    print('Rows, sorted within each prefix, SHA256',digest.hexdigest())
    assert [NUM[k] for k in ('records','mixed','max_n','union','overlap','disjoint')]==[76214,500,84,406,674,71]
if __name__=='__main__':main()
