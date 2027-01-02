"""§16.5. Rebuild the four denominator lists starting from a divisor
factorization for the final two unit fractions. Recompute all field,
height, and parity data; compare full sets, not just row counts.
"""
import sys
from pathlib import Path
from itertools import combinations
sys.path.insert(0,str(Path(__file__).resolve().parent))
from one_arithmetic import *
import q_multi as m
def s_mass(fs):return Q(1,2)-sum(Q(1,x) for x in fs)
def fractions(a,r,lo,F=0):
    if a<=0:return
    if r==2:
        # (p*x-q)(p*y-q)=q^2 for p/q=1/x+1/y.
        p,q=a.numerator,a.denominator
        for d in sw.divs(q*q):
            if d>q:continue
            x,b=divmod(q+d,p)
            y,c=divmod(q+q*q//d,p)
            if not b and not c and x>=lo and not F%x and not F%y:yield x,y
        return
    for x in (range(lo,int(r/a)+1) if not F else sw.divs(F)):
        if x<lo or a*x>r:continue
        for u in fractions(a-Q(1,x),r-1,x,F):yield (x,)+u
def two_roots(a,b,c):
    # a <= sqrt(b)+sqrt(c)
    assert b>=0 and c>=0
    A=a*a-b-c
    return a<=0 or A<=0 or A*A<=4*b*c
def possible_b(c,t,s):
    rho=Q(t-2,t+2)
    if c==8:return 16*s**3*rho**2*t<=49
    return two_roots(1,Q(2 if c%2 else 8,c),196*s/t)
def extras():
    small=[(x,y,z) for x in range(4,7) for y in range(x,11) for z in range(y,41)
           if 0<s_mass((x,y,z))<Q(1,40)]
    assert min(map(s_mass,small))==Q(1,420)
    for c in range(5,400):
        if not fundamental_d(c):continue
        for b in range(1,18):
            t=trace(least(c),b)
            # Global weak cutoff, check the first omitted value.
            if c==8:
                if not possible_b(c,t,Q(1,420)):break
            elif t>3528:break
            assert b<=16
            rho=Q(t-2,t+2)
            B=basic(c) if b%2 else 1
            a=isqrt((t+2)//B)
            assert t+2==a*a*B
            if possible_b(c,t,Q(1,40) if c==8 else Q(1,2)):
                for k in range(2*a+1,40*a+1):
                    if k*B%2:continue
                    s=Q(a,k)
                    if 2*c*rho*s*s>1 or not possible_b(c,t,s):continue
                    for fs in fractions(Q(1,2)-s,3,4,2*k*B):
                        yield ('K',*fs,c,b,k)
            for fs in small:
                s=s_mass(fs)
                k=a/s
                if k%1 or 2*k*B%lcm(4,*fs):continue
                if 2*c*rho*s*s<=1 and possible_b(c,t,s):yield ('K',*fs,c,b,int(k))
def denominators():
    for f in range(5,9):
        h=2*Q(f,f-4)
        if h%1:continue
        for k in range(4,1024):
            if s_mass((f,int(h),k))>0:yield ('A',f,int(h),k)
    for fam in fractions(Q(1,4),3,5):
        for i in range(3):
            f,h=fam[:i]+fam[i+1:]
            if fam[i]%2:continue
            for k in range(4,1024):
                if s_mass((f,h,k))>0:yield ('M',f,h,k,fam[i])
    for a in fractions(Q(1,2),5,4):
        for j,k in combinations(range(5),2):
            H,J=a[j],a[k]
            fs=[x for i,x in enumerate(a) if i!=j and i!=k]
            if H%2==J%2==0 and not 2*lcm(H,J)%lcm(*fs,4):yield ('R',*fs,H,J)
    yield from extras()
@cache
def by_square():
    out=defaultdict(list)
    for c in range(5,4097):
        if not fundamental_d(c):continue
        assert basic(c)==qs.normclass(c)
        for e in range(2):
            out[sw.sf(c*(basic(c) if e else 1))].append((c,e))
    return out
def fields(fs,tag):
    # Auxiliary rows with identical multiplicities may form a pair.
    for choices in product(*(fieldtypes(d,r) for d,r in Counter(fs).items())):
        fac=sum(choices,())
        z=next((u for u in fac if u[0]!=1),(1,1,0))
        n,d,g=z
        if n==2 and d<0 and not sw.issquare(g//abs(d)):continue
        if tag=='A' and n>1:continue
        if tag=='M' and n==3:continue
        yield z
@cache
def all_fields(fs,tag):return tuple(fields(fs,tag))
@cache
def lift(c,e,A,L):
    eq=[]
    for p,i in prime(A):
        if p==2:continue
        h=period(c,p,2*i)
        if h%2 or (trace(least(c),h//2,p**(2*i))+2)%(p**(2*i)):return False
        eq.append((h//2,h))
    for p,i in prime(L):
        if p!=2:eq.append((0,period(c,p,i)))
    for j,z,r,q in two_data(c,e):
        if q<2*val(A,2):continue
        if j==2:
            k=j+max(0,(val(L,2)-r+1)//2)
            dy=(0,z<<k)
        elif r<val(L,2):continue
        else:dy=(z<<j,z<<(j+1))
        if stack(eq+[dy]):return True
    return False
@cache
def starters(fs,tag,paired,fixed):
    L=lcm(*fs,4)
    s=s_mass(fs)
    g=gcd(int(s*L),L)
    if g&(g-1):return ()
    K=(1/s+2)**2
    ans=[]
    for n,d,G in all_fields(fs,tag):
        if tag=='M' and n==2 and G!=paired:continue
        for c,e in by_square()[sw.sf(prod(fs)*(abs(d) if n==2 else 1))]:
            if c>K or fixed and fixed!=c:continue
            v=progs(c,(4,4,*fs),e)
            if v:ans.append((c,e,(n,d,G),min(k for k,r,t in v)))
    return ans
def proposals(t):
    tag=t[0]
    fs=tuple(sorted(t[1:4]))
    L=lcm(4,*fs)
    s=s_mass(fs)
    paired=t[1] if tag=='M' and t[1]==t[2] else 0
    fixed=t[4] if tag=='K' else 0
    for c,e,u,n0 in starters(fs,tag,paired,fixed):
        if tag=='K':
            k,b=t[6],t[5]
            B=basic(c) if b%2 else 1
            F=lcm(L,k*B//gcd(B,basic(c) if e else 1))
            y=trace(least(c),b)
            J=s*s*Q(y-2,y+2)
        else:
            F=lcm(L,*t[4:])
            J=0
        if c*(s*s+J-Q(4,F*F))>1:continue
        if lift(c,e,int(s*F),L):yield (t,c,e,n0,F,u)
def reference(t):
    fs=tuple(sorted(t[1:4]))
    s=s_mass(fs)
    for c,e,types,n0,F in m.arithmetic(t,fs,s):
        for u in types:yield t,c,e,n0,F,u
def count(data):return tuple(Counter(d[0] for d in data)[k] for k in 'AMRK')
def run_prefix():
    v=set(denominators())
    assert v=={t for t in m.cases() if s_mass(t[1:4])>0}
    print('Denominator tuples',count(v))
    assert count(v)==(3050,57120,2282,2369)
    ans={x for t in v for x in proposals(t)}
    ref={x for t in v for x in reference(t)}
    assert ref==ans,(len(ref),len(ans),list(ref-ans)[:3],list(ans-ref)[:3])
    u={t for t,c,e,n0,F,g in ans}
    byclass={a[:-1] for a in ans}
    z=tuple(Counter(t[0] for t,c,e,n0,F in byclass)[k] for k in 'AMRK')
    assert z==(170,567,1954,115)
    print('Parities',z,'in',len(u),'tuples. With field choices',len(ans))
    return sorted(ans)
if __name__=='__main__':run_prefix()
