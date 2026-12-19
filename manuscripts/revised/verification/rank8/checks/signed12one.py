"""Four static signed positions in discriminant twelve.

Only the integral moment identities, individual indicator projections and
signed character row conditions in the text are used. The helper files
signed12join and signed12frame have no saved spectra as inputs.
"""
from bisect import bisect_left, bisect_right
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement as reps
from math import gcd, isqrt, lcm, prod

from highpu import fundamental as disc
from signedhigh import trace_gcd
from signedone import divs, root, scales
from signedsmall import Small

f = Small(12)
T, C, B, M = f.T, f.C, f.B, f.M
tt = 1200000


def short_bounds():
    # At t<=1/tt, b is half the trace at a static label. When it is odd
    # we retain even the cases of a repeated multiple of six above 12.
    t = Q(1,tt)
    H = 4*(3*t+root(7*t))
    assert H < Q(98,10000)
    rows=[]
    for a in range(4,53,2):
        for b in range(isqrt(8*a)+1):
            if b%2 and (a%6 or a<12):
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
        if h*h<Q(1,3):
            yield x,(Q(1,3)-h*h)/2


def determinant(e,j,fs,L):
    # L>1 specifies one conjugate pair over K of codegree L.
    d=B[e]*B[j]*prod(fs)
    rest=list(fs)
    if L>1:
        d*=12
        for _ in range(2):
            rest.remove(L)
    if len(rest)==4 and len(set(rest))==1:
        return True
    ds=[1]
    for g,r in Counter(rest).items():
        if r>=2:
            ds += [v*abs(a) for v in ds for a in range(-g,g+1)
                   if abs(a)>1 and disc(a) and 2*g%a==0]
    return any(isqrt(d*z)**2==d*z for z in ds)


def fixed():
    # When L>=18 each of the two other codegrees is bounded.
    for L in range(18,79,6):
        for a in range(4,10):
            for b in range(a,39):
                x=1-Q(2,L)-Q(1,a)-Q(1,b)
                if x>Q(601,1000):
                    break
                for j in (1,2):
                    if determinant(2,j,(a,b,L,L),L):
                        yield (a,b,L),x.numerator,x.denominator,lcm(L,x.denominator),j%2,1


def fixed_records(labels):
    for (a,b,L),n,e,j,q,l,k in f.two_free(labels,tt,43):
        A=C[e]+l*C[j]
        if k%a or k%b or j<2 or (k//l)%f.H[j] or A-2*(k//L)<=q*C[n]:
            continue
        if (M[e]+l*M[j])%k:
            continue
        if (24*(T[n]-2)*q*q//B[n]+12*(T[e]-2)//B[e]
            +12*l*l*(T[j]-2)//B[j])>4*k*k:
            continue
        yield (n,e,j,q,l,k,A),tuple(sorted([a,b,L,L]))


def parameters(L):
    assert C[-2]>4*L**3*tt**8
    for gap in range(1,len(T)-3):
        if T[gap]>4*tt**2+2:
            break
        for par in (0,1):
            be,bn=B[par],B[(par+gap)%2]
            step=bn//gcd(bn,be)
            for q in range(step,isqrt(tt*bn//be)+1,step):
                a=q*q*be//bn
                d=a*(T[gap]-2)
                if a*a+1>=a*T[gap] or d>=tt**2:
                    break
                for e in range(par,len(T)-gap,2):
                    n=e+gap
                    if n<3:
                        continue
                    U=q*C[n]
                    # At fixed gap and parity C_n/C_e increases with e.
                    if tt*C[e]*43<=100*U or 4*L**3*d**4<2*U:
                        break
                    gs=trace_gcd(d,T[e],be,C[e])
                    if 4*L**3*d*d*gs*gs>=2*U:
                        yield n,e,q,d,gs


def options(L):
    # Used with L=1 or 12. The signed W-moment is integral without L.
    for n,e,q,d,gs in parameters(L):
        U=q*C[n]
        O=12*q*q*(T[n]-2)//B[n]
        minK=max((100*U+42)//43,isqrt((O-1)//2)+1)
        maxK=tt*C[e]-1
        if minK>maxK:
            continue
        step=lcm(q*f.Hn[n],f.Hn[e],L)
        be=B[e]
        lmax=gcd(L*gs,M[e])
        for j in range(n-1,1,-1):
            if lmax*C[j]<=U-C[e]:
                if lmax*isqrt(T[j]+2)<=U-C[e]:
                    break
                continue
            lo=(U-C[e])//C[j]+1
            hi=(maxK*62//100-C[e])//C[j]
            if lo>hi:
                continue
            K0=abs(L*gs*(T[e]-T[j]))
            if K0 and (K0<minK or K0%step):
                continue
            bj=B[j]
            ds=divs(lmax)
            for l in ds[bisect_left(ds,lo):bisect_right(ds,hi)]:
                if l*be%bj:
                    continue
                m=l*l*be//bj
                if m==1:
                    continue
                A=C[e]+l*C[j]
                K=gcd(K0,4*L*d*d*(m-1)//be,M[e]+l*M[j])
                if K<minK or 100*A>62*K or K%step:
                    continue
                step1=lcm(step,l*f.H[j])
                if K%step1:
                    continue
                V=12*(T[e]-2)//be+12*l*l*(T[j]-2)//bj
                low=max(minK,isqrt((2*O+V-1)//4)+1,(100*A+61)//62)
                high=min(K,20*A,maxK)
                if low<=high:
                    for k in scales(K,step1,low,high):
                        if not pow(B[n]*(k//q),k.bit_length(),k):
                            yield n,e,j,q,l,k,A


def statics(p,L):
    n,e,j,q,l,k,A=p
    if L==1:
        lim=400 if 2000*C[e]<k else k
        m=k-A
        for g in range(4,4*k//m+1):
            if k%g:
                continue
            u=m-k//g
            for h in range(g,3*k//u+1):
                if k%h:
                    continue
                r=u-k//h
                if r<=0:
                    continue
                for v in range(max(h,k//r+1),min(2*k//r,lim)+1):
                    if k%v:
                        continue
                    a=r-k//v
                    if k%a==0 and v<=k//a<=lim:
                        yield g,h,v,k//a
    else:
        a=k-A-2*(k//L)
        if a<=0 or a*2>k or q*C[n]>=A-2*(k//L):
            return
        for g in range(4,2*k//a+1):
            if k%g:
                continue
            d=a-k//g
            if d>0 and k%d==0 and k//d>=g:
                yield tuple(sorted([L,L,g,k//d]))


def filtered(L):
    for p in options(L):
        for fs in statics(p,L):
            if determinant(p[1],p[2],fs,L):
                yield p,fs


def ordinary(p,fs):
    n,e,j,q,l,k,A=p
    return list(f.ordinary(((e,k),(j,k//l)),n,q,fs))


def screen(p,fs,R):
    n,e,j,q,l,k,A=p
    t=Q(C[e],k)
    h=3*t+root(7*t*(1-t))
    if sum(2*(Q(1,2)-Q(3,b))**2 if b%2 else
           2*max(0,Q(1,2)-Q(2,b)-root(Q(8,b)))**2 for b in fs)>4*h:
        return False
    for D,z in R:
        if any(z.count(x)!=fs.count(x) for x in set(z+fs) if x%2):
            continue
        if sum(8*(Q(1,8)-Q(1,a))**2 for a in z if a%3)>h:
            continue
        m=sum(Q(C[i],a)**2 for i,a in D)+sum(Q(2,g*g) for g in z)
        if 3*m-1+t<=h:
            return True
    return False


def stages():
    Z=list(short_bounds())
    print("Twelve, one supplementary signed pair, tiny t",
          len(Z),min(x for x,y in Z),max(y for x,y in Z)<Q(44,1000))
    assert all(x>Q(38,100) and y<Q(44,1000) for x,y in Z)
    labels=list(fixed())
    extra=list(fixed_records(labels))+list(filtered(12))
    joined=[(p,fs,r) for p,fs in extra for r in ordinary(p,fs)]
    print("  fixed character field K",len(labels),len(extra),joined)
    assert len(joined)==1
    A=list(filtered(1))
    J=[(p,fs,r) for p,fs in A for r in [ordinary(p,fs)] if r]
    out=[(p,fs) for p,fs,r in J if screen(p,fs,r)]
    print("  rational X at static labels",len(A),len(J),len(out))
    return out


def run():
    from signed12join import moments
    from signed12frame import frames_check
    L=moments(stages())
    frames_check(L)


if __name__=="__main__":
    run()
