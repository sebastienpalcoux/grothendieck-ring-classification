"""Discriminant eight, small t and one supplementary signed pair."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement as reps
from math import isqrt, prod

from highpu import fundamental as disc
from signedone import root
from silverdata import B,C,T,f,primitive
tt = 1200000


def short_bounds():
    # At t<=1/tt, b is half the trace at a static label. When it is odd
    # we retain even the cases of a repeated multiple of four from eight on.
    t = Q(1,tt)
    H = 4*(3*t+root(7*t))
    assert H < Q(98,10000)
    rows=[]
    for a in range(4,53,2):
        for b in range(isqrt(8*a)+1):
            if b%2 and (a%4 or a<8):
                continue
            err=2*(Q(b+2,a)-Q(1,2))**2
            if err<=H:
                rows.append((a,b,err))
    for data in reps(rows,4):
        room=H-sum(r[2] for r in data)
        if room<0:
            continue
        fs=tuple(a for a,b,d in data)
        if any(b%2 and fs.count(a)<2 for a,b,d in data):
            continue
        x=1-sum(Q(1,a) for a in fs)
        r=1-sum(Q(b,a) for a,b,d in data)
        P=8-sum(Q(b*b,a) for a,b,d in data)
        if x<=0 or P*x<r*r or 2*sum(Q(b*b,a*a) for a,b,d in data)+r*r/2>1:
            continue
        if abs(r+2*x-1)>root(room)+H/4:
            continue
        p=2*(x.denominator*t)**2/(x-t)
        err=2*root((t+p)*P)
        h=max(x-t-2*p,abs(x+r)-t-2*p-err,abs(x-r)-t-2*p-err)
        if h*h<Q(1,2):
            yield x,(Q(1,2)-h*h)/2,fs



def determinant(e,j,fs,L):
    d=B[e]*B[j]*prod(fs)
    rest=list(fs)
    if L>1:
        d*=8
        for _ in range(2): rest.remove(L)
    if len(rest)==4 and len(set(rest))==1:
        return True
    ds=[1]
    for g,r in Counter(rest).items():
        if r>=2:
            ds += [v*abs(a) for v in ds for a in range(-g,g+1)
                   if abs(a)>1 and disc(a) and 2*g%a==0]
    return any(isqrt(d*z)**2==d*z for z in ds)

def ordinary():
    for u in range(3):
        for ws in reps([Q(1,i) for i in range(2,9)],u):
            for six in range(4-u):
                l=6-2*u-2*six
                for ts in reps([8]+list(range(12,101,6)),l):
                    gs=tuple(sorted([6,12]*six+list(ts)))
                    s=1-sum(Q(1,j) for j in gs)-sum(ws)
                    O=Q(49,50)*s*s+sum(w*w/2 for w in ws)
                    if s>0 and O<Q(127,1000):
                        yield s,ws,gs


def short(i):
    n=max(8,i+1)
    for b in range(f.H[i],9*C[i]+1,f.H[i]):
        w=Q(C[i],b)
        s=Q(1,2)-w
        if s<=0:
            continue
        O=Q(T[i]-2,B[i]*b*b)+s*s*Q(T[n]-2,T[n]+2)
        if O<Q(125001,10**6):
            yield b,s


def run():
    L=[(x,o,fs) for x,o,fs in short_bounds() if
        any(determinant(2,j,fs,1) for j in (2,3))]
    print("Eight, one pair, tiny t. Static records, minimum x",len(L),min(x for x,o,fs in L))
    assert all(x.denominator<=144 and x.denominator/x<380 and o<Q(127,1000)
               and all((2*3*5*7*11)**5%a==0 for a in fs) for x,o,fs in L)
    A=sorted(set(fs for x,o,fs in L if o>Q(115,1000)))
    print("  at ordinary energy above .115",A)
    assert A==[(4,8,8,18),(4,8,12,24),(4,8,16,16),(4,12,12,12),(8,8,8,8)]
    R=list(ordinary())
    S=set(s for s,w,g in R)
    print("  ordinary with only index one outside D",len(R),len(S),min(S),max(s.numerator for s in S))
    assert len(S)==22 and min(S)==Q(1,24) and max(s.numerator for s in S)==95
    assert all((2*3*5*7*11)**5%s.denominator==0 for s in S)
    P={n:primitive(n) for n in range(7,100)}
    assert min(P[n] for n in range(10,100))==269
    assert not any(s.numerator%z==0 for s in S for z in P.values())
    B0=[(i,b,s) for i in range(2,10) for b,s in short(i)]
    print("  second ordinary index 2 to 9, records",len(B0))
    for i,b,s in B0:
        assert s.numerator<16000
        assert not any(s.numerator%P[n]==0 for n in range(max(8,i+1),100))
        if i<=5:
            assert b<=236
            for e in range(15,(b+1)//2+1):
                z=primitive(e)
                assert pow(b,z.bit_length(),z)
        else:
            v=max(2,(b&(-b)).bit_length()-1)
            assert v<=14
            # scale b is at most 9*C_i. Direct lattice distance at its valuation.
            err=3*(Q(1,tt)+Q(34,tt**2)+Q(76,100)*(Q(1,T[i]-1)+Q(1,T[max(8,i+1)]-1)))
            assert err<1-root(Q(2))*isqrt((4**v)//2)/(2**v)


if __name__=="__main__":
    run()
