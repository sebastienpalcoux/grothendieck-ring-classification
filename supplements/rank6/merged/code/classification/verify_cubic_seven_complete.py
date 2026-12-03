"""Exact arithmetic and orbit bounds for the fully self-dual cubic field of conductor seven."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, combinations_with_replacement, product
import json
from math import isqrt, prod, gcd
from pathlib import Path
import sys

try:
    from verify_cubic_thirteen_complete import real_quadratic_options, valuation_two
except ImportError:
    from r9_verify_cubic_thirteen_complete import real_quadratic_options, valuation_two
from sympy import Matrix, Rational, eye, diag, factorint, mobius, totient

T = Q(1,10**6)
SLOPES = tuple(map(Q, ("1/4","1/2","3/4","1","5/4","3/2","2","3","4","8")))
ROUNDING = 10**9


@cache
def sqrt_up(x):
    n = isqrt((x.numerator*ROUNDING**2)//x.denominator)
    return Q(n+1,ROUNDING)


@cache
def factors(n):
    return factorint(n)


def signs_at_prime(x,p):
    e=0
    while x % p == 0:
        e += 1
        x //= p
    unit = 1 if pow(x%p,(p-1)//2,p)==1 else -1
    return e%2,unit


def local(triple,disc):
    s=1-sum(Q(1,x) for x in triple)
    a=-valuation_two(s)
    C=prod(triple)*disc
    e=valuation_two(C)
    if a<max(valuation_two(x) for x in triple) or (a-e)%2:
        return False
    unit=2**a*s
    if (unit.numerator*pow(unit.denominator,-1,4)-2-(C>>e))%4:
        return False
    rational=list(triple)
    if disc!=1:
        f=next(x for x in triple if triple.count(x)>=2)
        rational.remove(f)
        rational.remove(f)
        h=rational[0]
        for p,k in factors(f).items():
            if (p>2 and k==1 and h%p and disc%p==0
                    and p%7 not in (0,1,6)):
                return False
        complementary=rational+[2*f,2*disc*f]
    else:
        complementary=list(triple)
    for x in rational:
        other=list(triple)
        other.remove(x)
        for p,k in factors(x).items():
            if (k==1 and all(y%p for y in other)
                    and (p!=7)):
                return False
    for p in factors(C):
        if p==2 or p%7 in (1,6):
            continue
        data=[signs_at_prime(z,p) for z in [C,C,C]+complementary]
        odd=[u for v,u in data if v==1]
        # The determinant is square. Even-valuation entries occur an
        # even number of times in mixed factors of the Hasse invariant.
        assert len(odd)%2==0
        sign=(-1 if p%4==3 and (len(odd)*(len(odd)-1)//2)%2 else 1)
        if odd and sign*prod(odd)<0:
            return False
    return True


@cache
def harmonic_q_max(s):
    # s is a lower bound on the trace. The right side decreases with x.
    x=(s-3*T)/2
    if 7*x*x>1:
        return -100
    w=7*x*x
    ceilings=[]
    for u in SLOPES:
        peak=sqrt_up((1+u+u*u)/7)
        at_one=sqrt_up((1-u+u*u)/7)
        ceilings.append(2*((1-w)*peak+w*at_one-x)/u+3*T+3*Q(9,4000))
    return min(ceilings)


@cache
def choices(f,half=False):
    if f%2:
        return (Q(1),)
    if half:
        return tuple(Q(j,2) for j in range(-2*f,2*f+1)
                     if 3*j*j<=4*f*f and (j-2)**2<=20*(f-1))
    return tuple(Q(j) for j in range(-f,f+1,2)
                 if 3*j*j<=f*f and (j-1)**2<=5*(f-1))


def finite_indicators(triple,disc):
    qmax=harmonic_q_max(1-sum(Q(1,x) for x in triple))
    if qmax < 0:
        return []
    if disc==1:
        weights=[(f,1,choices(f)) for f in triple]
    else:
        f=next(x for x in triple if triple.count(x)>=2)
        rest=list(triple)
        rest.remove(f)
        rest.remove(f)
        weights=[(f,2,choices(f,True)),(rest[0],1,choices(rest[0]))]
    retained=[]
    for js in product(*(options for _,_,options in weights)):
        values=[j/f for j,(f,_,_) in zip(js,weights)]
        q=1-sum(m*l for l,(_,m,_) in zip(values,weights))
        if (q<=qmax and q*q+3*sum(m*l*l for l,(_,m,_) in zip(values,weights))<=1):
            retained.append(js)
    return retained


def verify_tail():
    assert 7*(1-Q(3,13)-3*T)**2>4
    assert 7*(1-Q(1,5)-Q(2,100)-3*T)**2>4
    assert (Q(7,30)*100-1)**2>5*99
    assert Q(1,2)-2*Q(7,30)>harmonic_q_max(Q(3,4)-Q(2,100))
    assert (Q(23,1000)*10000-1)**2>5*9999
    for a in range(4,13):
        for b in range(a,100):
            if (a,b) in ((4,4),(4,5),(5,5),(6,6)):
                continue
            s=1-Q(1,a)-Q(1,b)-Q(1,10000)
            if 7*(s-3*T)**2>4:
                continue
            js=list(product(choices(a),choices(b)))
            if a==b and real_quadratic_options(a):
                js.extend((j,j) for j in choices(a,True))
            ceiling=harmonic_q_max(s)
            for ja,jb in js:
                if (a,b)==(4,8) and (ja-jb)%4!=2:
                    continue
                la,lb=ja/a,jb/b
                qlo=1-la-lb-Q(23,1000)
                assert qlo>ceiling or max(0,qlo)**2+3*(la*la+lb*lb)>1


def profiles():
    result={}
    for a in range(4,13):
        for b in range(a,100):
            if (a,b) in ((4,4),(4,5),(5,5),(6,6)):
                continue
            for h in range(b,10001):
                triple=(a,b,h)
                if a*b*h%2:
                    continue
                s=1-sum(Q(1,x) for x in triple)
                if 7*(s-3*T)**2>4:
                    break
                ds=[1]
                for f in set(triple):
                    if triple.count(f)>=2:
                        ds.extend(real_quadratic_options(f))
                for d in ds:
                    if not local(triple,d):
                        continue
                    js=finite_indicators(triple,d)
                    if (a,b)==(4,8) and d==1:
                        js=[v for v in js if (v[0]-v[1])%4==2]
                    if js:
                        result[(triple,d)]=js
    return result


PAIRS=tuple(combinations_with_replacement(range(3),2))
METRIC=diag(3,1,1,1)


def psd(m):
    for k in range(1,m.rows+1):
        for ix in combinations(range(m.rows),k):
            if m.extract(ix,ix).det()<0:
                return False
    return True


@cache
def blocks(f):
    gs=[gcd(f[i],f[j]) for i,j in ((0,1),(0,2),(1,2))]
    choices_j=[range(1-x,x) for x in gs]
    result=[]
    for js in product(*choices_j):
        M=Matrix.zeros(4)
        M[0,0]=1-sum(Rational(1,t) for t in f)
        for i in range(3):
            M[0,i+1]=Rational(1,f[i])
            M[i+1,0]=Rational(3,f[i])
        for num,g,(i,j) in zip(js,gs,((1,2),(1,3),(2,3))):
            M[i,j]=M[j,i]=Rational(num,g)
        for i in range(1,4):
            M[i,i]=1-sum(M.row(i))
        M2=M*M
        if any(M2[i,i]>1 or M[i,i]<2*M2[i,i]-1 for i in range(1,4)):
            continue
        if any(f[k]%2 and (min(factors(f[k]))-1)*(M[k+1,k+1]-M2[k+1,k+1])
               <M2[k+1,k+1]-1 for k in range(3)):
            continue
        if not psd(METRIC*(M+eye(4)/2)) or not psd(METRIC*(eye(4)-M)):
            continue
        lower=(2*M2*(eye(4)+M).inv())[0,0]
        result.append((js,M,M2,lower))
    return result


@cache
def twist_means(g):
    orders=[1,2,4,8] if g%2==0 else [1]
    for p in factors(g):
        if p!=2:
            orders=[n*p**k for n in orders for k in range(3)]
    return {(Q(mobius(n),totient(n)),Q(mobius(n//gcd(n,2)),totient(n//gcd(n,2))))
            for n in orders}


def certificate_target(triple,js,M,M2):
    l=[Rational(j)/f for f,j in zip(triple,js)]
    return ([(eye(4)-M2)[1+i,1+j] for i,j in PAIRS]
            +[(M-M2)[1+i,1+j] for i,j in PAIRS]
            +[3*M2[0,1+i]-3*l[i] for i in range(3)])


@cache
def verifies_forms(f,coeffs):
    # The quadratic form of a separator is tested on every active support.
    for n in (1,2,3):
        for inds in combinations(range(3),n):
            g=gcd(*(f[i] for i in inds))
            for m,t in twist_means(g):
                A=Matrix.zeros(3)
                for k,(i,j) in enumerate(PAIRS):
                    a=coeffs[k]+m*coeffs[6+k]
                    if i==j:
                        A[i,i]+=a
                    else:
                        A[i,j]+=a/2
                        A[j,i]+=a/2
                for i,j in product(range(3),repeat=2):
                    A[i,j]+=t*Q(coeffs[12+i]+coeffs[12+j],2)
                if not psd(A.extract(inds,inds)):
                    return False
    return True


def low_cases(entries):
    for (f,d),values in entries.items():
        a,b,h=f
        if a==4 and b%2 and h%2:
            assert 1-Q(1,b)-Q(1,h)>2*sqrt_up(Q(1,7))+3*T+3*Q(9,4000)
            continue # isolated four-row at two odd companions (see proof)
        if (a,b,h)==(4,10,10):
            continue # unramified-five collision
        assert d==1,(f,d)
        for js,M,M2,lower in blocks(f):
            for J in values:
                l=[Rational(j)/n for j,n in zip(J,f)]
                q=1-sum(l)
                if lower>(1+q)/2:
                    continue
                v=Matrix([q]+[3*x for x in l])
                e=Matrix([1,0,0,0])
                error=M*(e-v)
                if 1-q*q-3*sum(x*x for x in l) < (error.T*METRIC*error)[0]/3:
                    continue
                if a==4 and b%2 and h%2==0 and (4+h)%4==0:
                    if (J[0]-J[2]-(4+h)//2)%4:
                        continue
                if f[:2]==(4,7):
                    assert js[0]==js[1]==0 and J[0]==2
                    k=7*M[2,3]
                    if k==0 and h>=72:
                        comp=Rational(6,h)-Rational(12,h*h)
                        assert (Rational(1,4)+Rational(3,4*h))**2>Rational(3,4)*comp
                        continue
                    if k!=0:
                        if (7+h)%49 or (J[2]-1)%7:
                            continue
                        assert k in (1,2,3)
                yield f,tuple(int(x) for x in J),js,M,M2


def main():
    verify_tail()
    # Common-support four-rows have h=8 mod 16 and all indicators +1.
    for h in (8,24,40,56,72,88):
        upper=max(2+2*(a+b+r) for a,b,r in product(range(-10,11),repeat=3)
                  if 2+4*a*a+4*b*b+2*r*r==h and min(a,b,r)<0)
        assert 1-Q(upper,h)>=Q(3,4)
    assert (Q(88,4)-1)**2>5*87
    assert harmonic_q_max(Q(3,8))<Q(3,4)
    entries=profiles()
    assert len(entries)==42
    witness_path=Path(__file__).with_name('cubic_seven_separators.json')
    if not witness_path.exists():
        witness_path=Path(__file__).with_name('r9_cubic_seven_separators.json')
    witnesses=json.loads(witness_path.read_text())
    used=set()
    for f,J,js,M,M2 in low_cases(entries):
        key=','.join(map(str,f+J+js))
        u=tuple(witnesses[key])
        assert verifies_forms(f,u),key
        assert sum(x*y for x,y in zip(u,certificate_target(f,J,M,M2)))<0,key
        used.add(key)
    assert used==set(witnesses)
    print('Verified all conductor-seven prefixes and',len(used),'exact separators.')


if __name__=='__main__':
    main()
