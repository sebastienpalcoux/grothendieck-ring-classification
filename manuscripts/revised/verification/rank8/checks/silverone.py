"""Finite signed spectra at discriminant eight with four static positions."""
from bisect import bisect_left,bisect_right
from fractions import Fraction as Q
from math import gcd,isqrt,lcm
from signedhigh import trace_gcd
from signedone import divs,scales,root
from silverdata import f,B,T,M,C
from silveronelow import tt,determinant


def threshold(L):
    for a in (300,600,1200,2000,5000,15000,60000,160000):
        if L>1 and Q(1,2)-Q(2,L)-root(Q(4,L))>root(3*Q(1,a)+root(Q(7,a))):
            return a
    return tt


def parameters(L,tt):
    assert C[-2]>4*L**3*(2*tt)**8
    for gap in range(1,len(T)-3):
        if T[gap]>4*(2*tt)**2+2:
            break
        for par in (0,1):
            be,bn=B[par],B[(par+gap)%2]
            step=bn//gcd(bn,be)
            for q in range(step,isqrt(2*tt*bn//be)+1,step):
                a=q*q*be//bn
                d=a*(T[gap]-2)
                if a*a+1>=a*T[gap] or d>=2*tt**2:
                    break
                for e in range(par,len(T)-gap,2):
                    n=e+gap
                    if n<3:
                        continue
                    U=q*C[n]
                    # At fixed gap and parity C_n/C_e increases with e.
                    if tt*C[e]*51<=100*U or 4*L**3*d**4<2*U:
                        break
                    gs=trace_gcd(d,T[e],be,C[e])
                    if 4*L**3*d*d*gs*gs>=2*U:
                        yield n,e,q,d,gs


def options(L):
    # L clears irrational X contributions. The signed W-moment is integral without L.
    tt=threshold(L)
    for n,e,q,d,gs in parameters(L,tt):
        U=q*C[n]
        O=8*q*q*(T[n]-2)//B[n]
        minK=max((100*U+50)//51,isqrt((O-1)//2)+1)
        maxK=tt*C[e]-1
        if maxK<L:
            continue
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
            hi=(maxK*73//100-C[e])//C[j]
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
                if K<minK or 100*A>73*K or K%step:
                    continue
                step1=lcm(step,l*f.H[j])
                if K%step1:
                    continue
                V=8*(T[e]-2)//be+8*l*l*(T[j]-2)//bj
                low=max(minK,isqrt((2*O+V-1)//4)+1,(100*A+72)//73)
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
            for h in range(max(g,k//u+1),min(3*k//u,lim)+1):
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
            if max(fs)>400 and 2000*C[p[1]]<p[5]:
                continue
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




def labels():
    for a in (8,12):
        for b in range(a,101,4):
            x=1-Q(2,a)-Q(2,b)
            if x>=Q(73,100):break
            if b==a:continue
            yield (a,b),x.numerator,x.denominator,lcm(a,b),0,1
def pairs():
    for (a,b),n,e,j,q,l,k in f.two_free(list(labels()),tt,51):
        A=C[e]+l*C[j]
        if j<2 or (k//l)%f.H[j] or A-2*(k//a+k//b)<=q*C[n]:continue
        if (M[e]+l*M[j])%k:continue
        if 16*q*q*(T[n]-2)//B[n]+8*(T[e]-2)//B[e]+8*l*l*(T[j]-2)//B[j]>4*k*k:continue
        yield (n,e,j,q,l,k,A),(a,a,b,b)


def stages():
    A=list(filtered(1))
    D=list(pairs())
    assert not any(screen(p,fs,ordinary(p,fs)) for p,fs in D)
    print("Eight, four static positions. Two unequal irrational pairs, labels and spectra",
          len(list(labels())),len(D))
    B=[(p,fs,L) for L in range(8,10001,4) for p,fs in filtered(L)]
    R=[(p,fs,r) for p,fs in A if (r:=ordinary(p,fs)) and screen(p,fs,r)]
    V=[(p,fs,L) for p,fs,L in B if screen(p,fs,ordinary(p,fs))]
    print("  rational X, spectra and screened",len(A),len(R))
    print("  irrational X, spectra and screened",len(B),len(V))
    return R,V


def local_obstructions(R,V):
    """The proof uses all seventeen signed lists before computing indicators."""
    from silveronejoin import pairs_ne,values
    assert not any(fs.count(L)==4 or list(pairs_ne(p,fs,L)) for p,fs,L in V)
    target={
        (3,1,2,56,28):[(4,4,8,8)],
        (4,0,3,112,28):[(4,4,16,16),(4,8,8,8)],
        (6,0,4,672,96):[(4,4,14,14)],
        (6,2,4,840,140):[(4,4,5,20),(4,4,8,8)],
        (6,2,4,960,60):[(4,6,160,240),(4,6,192,192),(5,6,20,96),(6,8,8,96)],
        (12,4,8,97920,2880):[(4,6,6,64)],
        (12,4,8,102816,3024):[(4,4,9,144)],
        (12,4,8,114240,3360):[(4,4,8,32)],
        (12,4,8,128520,3780):[(4,6,6,9)],
        (12,4,8,134640,3960):[(4,4,6,24)],
        (12,4,8,157080,4620):[(4,4,8,8)],
        (12,4,4,171360,140):[(4,4,4,144)],
    }
    seen={}
    count=0
    for p,fs,ordinary_lists in R:
        X=list(values(p,fs))
        if not X:
            continue
        n,e,j,q,l,k,A=p
        assert q==1
        count+=len(X)
        seen.setdefault((n,e,j,k,k//l),[]).append(fs)
        if k not in (112,672,102816,114240):
            continue
        # Keep only ordinary lists that individually pass the three inequalities.
        data={(tuple(sorted(W)),g) for W,g in ordinary_lists if screen(p,fs,[(W,g)])}
        if k==112:
            assert data=={
                (((1,14),(2,112),(4,112)),(4,4)),
                (((2,28),(2,56),(4,112)),(4,8)),
                (((1,28),(4,112)),(4,4,16,16)),
                (((1,28),(4,112)),(4,8,8,8)),
            }
        else:
            assert (len(data),min(g.count(6) for W,g in data))=={
                672:(6,3),102816:(2,3),114240:(4,2)}[k]
    assert count==26 and {a:sorted(w) for a,w in seen.items()}==target



def run():
    from silveronejoin import moments
    from silveroneframe import frames_check
    Z=stages()
    local_obstructions(*Z)
    # Additional indicator and character-table checks, independent of the local proof.
    L=moments(*Z)
    frames_check(L)


if __name__=="__main__":
    run()
