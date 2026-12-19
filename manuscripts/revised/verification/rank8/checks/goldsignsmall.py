"""Two supplementary signed pairs at five, k at most 100000."""
from math import isqrt,lcm
from fractions import Fraction as Q
from collections import defaultdict
from goldsignfourend import f,C,T,B,M,data,root,divs,active,trace_gcd

def statics(K,U):
    for a in divs(K):
        if a<4 or a*U<=K:continue
        if a*U>2*K:break
        b,r=divmod(K,U-K//a)
        if r:continue
        if any(isqrt(h*a*b)**2==h*a*b for h in (1,5)):
            yield a,b

def gen_pairs(k,epar,top):
    byM=defaultdict(list)
    big=[]
    for z in f.slots(k,epar,top):
        i,a,w,m,c=z
        if c>=k*k or (a%2 and w*(T[i]-1)>8*k):continue
        byM[m%k].append(z)
        if w*8>=k:big.append(z)
    if not big:return
    for e in range(epar,top-1,2):
        A=C[e]
        if A*4>k:continue
        cap=k*k-5*(T[e]-2)//B[e]
        for i,a,w,m,c in big:
            if (2*w+A)*2<k or c>=cap:continue
            for j,b,v,r,u in byM.get((-M[e]-m)%k,()):
                if (w,i,a)<(v,j,b) or u+c>cap or max(i,j)<2:continue
                U=k-A-w-v
                if U<2 or 2*U>k:continue
                if any((M[e]*T[e]**h+m*T[i]**h+r*T[j]**h)%k for h in (1,2)):continue
                for fs in statics(k,U):
                    if any(h&(h-1)==0 for h in fs) and e%3:continue
                    P=((e,k),(i,a),(j,b))
                    yield P,fs

def dimensions(P,fs):
    (e,k),(i,a),(j,b)=P
    U=C[e]
    F,G=fs
    for n in range(max(3,e+2,i+1,j+1),len(T)):
        if T[n]-2>k*k:break
        if 2*C[n]>k:continue
        for q in divs(k):
            V=q*C[n]
            if 2*V>k:break
            if q*B[e]%B[n] or k//q%f.Hn[n]:continue
            m=q*q*B[e]//B[n]
            if m*m+1>=m*T[n-e]:break
            if 5*q*q*(T[n]-2)//B[n]>k*k or pow(B[n]*(k//q),k.bit_length(),k):continue
            if V+k//a+k//b+k//F+k//G>k:continue
            yield P,fs,n,q

def small(first=2,last=100000):
    for k in range(first,last+1,2):
        top=0
        for n in range(3,len(T)):
            if T[n]-2>k*k:break
            if 2*C[n]<=k and k%f.Hn[n]==0:top=n
        for par in (0,1):
            if k%f.Hn[par] or top<3:continue
            yield from gen_pairs(k,par,top)

def reduction(P,fs,n,q):
    F,G=fs
    (e,k),(i,a),(j,b)=P
    L=F if F==G and F%5==0 else 1
    if F!=G and P[1]!=P[2]:
        x=5*B[e]*B[i]*B[j]*F*G
        if isqrt(x)**2!=x:return False
    if (1,2) in P and not any(z in P for z in ((1,10),(2,30),(2,50))):return False
    if q==1 and n-e==2 and any(h&(h-1)==0 for h in fs):return False
    if not any(t%2 for h,t in P if h%3) and sum(bool(h%3) for h,t in P)==1:return False
    if sum(k//a*C[i] for i,a in P if i%3)%(k&(-k)):return False
    if not any(h%3 for h,t in P) and n%3:return False
    U=q*C[n]
    if 5*q*q*(T[n]-2)//B[n]+sum(5*(T[i]-2)*(k//a)**2//B[i] for i,a in P if a%2)>k*k:return False
    d=q*q*B[e]//B[n]*(T[n-e]-2)
    s=trace_gcd(d,T[e],B[e],C[e])
    for r in (1,2):
        i,a=P[r]
        H=lcm(L,P[3-r][1])
        l=k//a
        m=l*l*B[e]//B[i]
        if (s*H)%l or (s*H*(T[e]-T[i]))%k or 4*d*d*(m-1)*H%(B[e]*k):
            return False
    return True

def matches2(P,fs,n,q):
    e,k=P[0]
    a=active(P)
    t=Q(C[e],k)
    h=3*t+root(7*t*(1-t))
    for R,G in f.ordinary(P,n,q,fs):
        if any(z==(1,2) for z in R) or R.count((1,3))>1:continue
        if sorted(z for z in R if z[1]%2)!=sorted(z for z in P if z[1]%2):continue
        if sorted(z for z in fs if z%2)!=sorted(z for z in G if z%2):continue
        if active(R)!=a:continue
        if (e%3 or (q==1 and n-e==2)) and any(g&(g-1)==0 for g in G):continue
        if sum(5*(k//b)**2*(T[i]-2)//B[i] for i,b in R)>k*k:continue
        if sum(8*(Q(1,8)-Q(1,b))**2 for b in G if b%3)+sum(16*(Q(1,8)-Q(C[i],2*b))**2 for i,b in R if b%3)>h:continue
        m=sum(Q(C[i],a)**2 for i,a in R)+sum(Q(2,g*g) for g in G)
        if 3*m-1+t<=h:yield R,G


def screen(P,fs,n,q):
    if fs!=(4,4):
        return True
    t=data(P[0])[0]
    H=sum(data(z)[1]**2 for z in P)/5
    assert t<Q(1,20) and H+(Q(1,2)-t)**2-Q(1,16)>Q(1,5)
    return root(Q(3,5))+2*root(8*sum(data(z)[2] for z in P))>=1

def charges(i,u):
    for b in range(1,u+1):
        for v in range(b%2,3*b,2):
            r=5*b*b-v*v if i%2 else b*b-5*v*v
            if r>0:
                yield b,r//4

def final(P,fs,n,q):
    # Only rational static evaluations remain on these three lists.
    (e,k),(i,a),(j,b)=P
    F,G=fs
    A,D=k//a,k//b
    R,S=k//F,k//G
    U=k-q*C[n]
    V=C[e]*(q*q*B[e]//B[n])
    for h,N in charges(i,(U-R-S-D)//A):
        for l,L in charges(j,(U-R-S-A*h)//D):
            w=U-A*h-D*l
            for r in range(1,(w-S)//R+1):
                s,t=divmod(w-R*r,S)
                if not t:
                    yield V+A*C[i]*N+D*C[j]*L+R*r*r+S*s*s

def run():
    Z=list(small())
    D=[r for z in Z for r in dimensions(*z)]
    X=[r for r in D if reduction(*r)]
    Y=[(r,list(matches2(*r))) for r in X]
    V=[r for r,G in Y if G]
    W=[r for r in V if screen(*r)]
    print('Five, two supplementary pairs through 100000',
          len(Z),len(D),len(X),len(V),sum(len(G) for r,G in Y),len(W))
    for r in W:print(*r)
    assert (len(Z),len(D),len(X),len(V),len(W))==(1620,4753,219,21,5)
    assert [r[0][0][1] for r in W]==[96,120,180,2400,3960]
    assert W[0]==(((3,96),(3,6),(3,6)),(4,16),9,1)
    assert W[-1]==(((10,3960),(10,360),(5,22)),(5,5),14,1)
    for R,G in matches2(*W[0]):
        assert all(4*C[i]<=a for i,a in R[1:])
    for P,fs,n,q in W[1:-1]:
        assert fs[0]!=fs[1] or fs[0]%5
        k=P[0][1]
        r=set(a%k for a in final(P,fs,n,q))
        print('  norm residues',k,len(r),sorted(r)[:6])
        assert 0 not in r

if __name__=='__main__':
    run()
