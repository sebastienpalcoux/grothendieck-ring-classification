"""Endpoint for three supplementary signed pairs in discriminant five."""
from fractions import Fraction as Q
from goldsignfour import f,C,T,B,M,pos,degree,data,base,root
from math import gcd,lcm
from collections import Counter
from signedone import divs
from signedhigh import trace_gcd
from collections import defaultdict

def short_slots(bs):
    for i in range(1,len(T)):
        if f.big(i,C[i]+1,bs):
            break
        for b in range(f.H[i],2*bs//(B[i]*C[i])+1,f.H[i]):
            if f.big(i,b,bs):break
            if 5*(T[i]-2)>=b*b*B[i] or b<=2*C[i] and (i,b)!=(1,2):
                continue
            w=Q(C[i],b)
            if b%2 and w*(T[i]-1)>8:continue
            yield i,b

def order(Z,W):
    x,y=degree(*Z);a,b=degree(*W)
    return not pos((x-a,y-b))

def labels(A=1000,tt=10000):
    pairs=list(short_slots(A))
    for I in short_slots(61):
        i,b=I;w,d,u=data(I)
        for H in pairs:
            if not order(I,H) or I==H==(1,3):continue
            m,a=H
            v,e,h=data(H)
            if I==(1,2) and not order(H,(2,50)):continue
            y=1-w-v
            if y<=Q(1,10000) or y>Q(65,100):continue
            L=lcm(b,a)
            # E>=500000
            lo=max(Q(1,10000),Q(0))
            hi=min(Q(173,1000),y,Q(1,tt) if tt<10000 else y)
            # minimize (t-.000004)^2+(y-t-2h)^2
            U=Q(1,250000)
            t=max(lo,min((y-2*h+U)/2,hi))
            if d*d+e*e+5*((t-U)**2+max(0,y-t-2*h)**2)>1:continue
            yield (I,H),y.numerator,y.denominator,L,None,max(i,m)

def large():
    for i,b in base(20000,5):
        if b%2 or not f.big(i,b,1000):
            continue
        if b < 5*C[i] < 2*b:
            y=Q(2,3)-Q(C[i],b)
            yield ((1,3),(i,b)),y.numerator,y.denominator,lcm(3,b),None,i

def sweeps():
    P=set(labels())
    Q0=set(labels(tt=100))
    assert Q0<=P
    yield P-Q0,100
    yield Q0,10000
    yield set(large()),14

def spectral(L,tt):
    for (I,H),n,e,j,q,l,k in f.two_free(sorted(L),tt,50):
        if k<=100000 or j<1 or (k//l)%f.H[j] or max(I[0],H[0],j)<2:
            continue
        P=((e,k),I,H,(j,k//l))
        if any((k//w)*B[e]%B[a] for a,w in P):
            continue
        if sum(5*(k//w)**2*(T[a]-2)//B[a] for a,w in P)>k*k:
            continue
        if any(sum((k//w)*M[a]*T[a]**u for a,w in P)%k for u in (0,1,2,3)):
            continue
        yield P,n,q


def base_k(k):
    nmax=0
    for n in range(3,len(T)):
        if 2*C[n]<=k:
            nmax=n
        if T[n]-2>k*k:
            break
    for e in range(nmax):
        if k%f.Hn[e] or 10000*C[e]<=k or 4*C[e]>k:
            continue
        for n in range(max(3,e+2),nmax+1):
            for q in divs(k):
                if 2*q*C[n]>k:
                    break
                if q*B[e]%B[n] or (k//q)%f.Hn[n]:
                    continue
                a=q*q*B[e]//B[n]
                if a*a+1>=a*T[n-e]:
                    break
                if 5*q*q*(T[n]-2)//B[n]>k*k or pow(B[n]*(k//q),k.bit_length(),k):
                    continue
                yield n,e,q

def gen(k,e,n):
    opts=[]
    cap=k*k-5*(T[e]-2)//B[e]
    for i,b,w,m,c in f.slots(k,e,n):
        if c>=cap or (b%2 and w*(T[i]-1)>8*k):
            continue
        opts.append((k>80 and f.big(i,b,80),i,b,w,m,c))
    opts.sort()
    bymass=defaultdict(list)
    for r in opts:
        bymass[r[3],r[4]%k].append(r)
    for z,A in enumerate(opts):
        big,i,I,a,d,v=A
        if big:
            break
        rest=k-C[e]-a
        u=(-M[e]-d)%k
        for G in opts[z:]:
            _,h,H,b,g,w=G
            if v+w>=cap or b>=rest:
                continue
            for Z in bymass.get((rest-b,(u-g)%k),()):
                _,j,J,c,m,r=Z
                if G>Z or v+w+r>cap or max(i,j,h)<2:
                    continue
                P=((e,k),)+tuple(sorted(((i,I),(h,H),(j,J))))
                if any(sum((k//b)*M[x]*T[x]**l for x,b in P)%k for l in (1,2,3)):
                    continue
                yield P

def small_k(first=2,last=100000):
    for k in range(first,last+1,2):
        pars=defaultdict(list)
        for n,e,q in base_k(k):
            pars[e].append((n,q))
        for e,nn in pars.items():
            for P in gen(k,e,max(t[0] for t in nn)):
                j=P[-1][0]
                for n,q in nn:
                    if j<n:
                        yield P,n,q

def necessary(p):
    P,n,q=p
    e,k=P[0]
    if P.count((1,3))>1:return False
    d=q*q*B[e]//B[n]*(T[n-e]-2)
    s=trace_gcd(d,T[e],B[e],C[e])
    for r,(i,b) in enumerate(P[1:]):
        L=lcm(*(a for z,(h,a) in enumerate(P[1:]) if z!=r))
        l=k//b
        m=l*l*B[e]//B[i]
        if (s*L)%l or (s*L*(T[e]-T[i]))%k or 4*d*d*(m-1)*L%(B[e]*k):
            return False
    return sum(i for i,b in P)%2==0 or len(set(P[1:]))<3

def valid(p):
    P,n,q=p
    e,k=P[0]
    if (1,2) in P and not any(z in P for z in ((1,10),(2,30),(2,50))):
        return False
    if sum(Q(T[i]-1,1)*data((i,b))[0] for i,b in P if b%2)>8:return False
    if sum((k//b)*C[i] for i,b in P if i%3)%(k&(-k)):return False
    if sum(k//b for i,b in P[1:])+q*C[n]>k:return False
    if 5*q*q*(T[n]-2)//B[n]+sum(5*(T[i]-2)*(k//b)**2//B[i] for i,b in P if b%2)>k*k:return False
    return True
def active(S):
    X=[(i,b) for i,b in S if i%3]
    return len(X),sum(data(z)[0] for z in X),sum((1 if i%3==1 else -1)*data((i,b))[1] for i,b in X)
def matches(p):
    P,n,q=p
    e,k=P[0]
    a=active(P)
    t=Q(C[e],k)
    h=3*t+root(7*t*(1-t))
    for R,G in f.ordinary(P,n,q):
        if any(z==(1,2) for z in R) or R.count((1,3))>1:continue
        if sorted(z for z in R if z[1]%2)!=sorted(z for z in P if z[1]%2):continue
        if active(R)!=a:continue
        if e%3 and any(g&(g-1)==0 for g in G):continue
        if sum(5*(k//b)**2*(T[i]-2)//B[i] for i,b in R)>k*k:continue
        if sum(8*(Q(1,8)-Q(1,b))**2 for b in G if b%3)+sum(16*(Q(1,8)-Q(C[i],2*b))**2 for i,b in R if b%3)>h:continue
        m=sum(Q(C[i],a)**2 for i,a in R)+sum(Q(2,g*g) for g in G)
        if 3*m-1+t<=h:yield R,G

def run():
    for L,tt in sweeps():
        Z=list(spectral(L,tt))
        print("Five, four signed pairs above 100000, bound, labels, solutions",tt,len(L),len(Z))
        assert not Z
    V=list(small_k())
    X=list(filter(necessary,V))
    Y=list(filter(valid,X))
    Z=[p for p in Y if next(matches(p),None)]
    print("  below or at 100000, reductions",len(V),len(X),len(Y),len(Z))
    assert not Z


if __name__=="__main__":
    run()
