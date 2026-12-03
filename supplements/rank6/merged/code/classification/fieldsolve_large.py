"""Integral trace and norm census for even-norm full-degree rank-six candidates."""
import sys
from sextic_odd import F, isqrt, lcm, points, prod, sp, upper_sqrt, field
from itertools import islice,product
from functools import lru_cache
from math import gcd
import numpy as np

@lru_cache(None)
def data(a,b):
    if (a,b)!=(13,13):
        u,_,_,g,mats,tau,G=field(a,b)
        return list(map(int,u)),sp.Matrix(g),list(map(sp.Matrix,mats)),sp.Matrix([tau.tolist()]),sp.Matrix(G)
    def beta(z):
        z%=13
        return -2*np.ones(6,dtype=int) if z==0 else np.eye(6,dtype=int)[min(z,13-z)-1]
    mats=[sp.Matrix(np.column_stack([beta(i+j)+beta(i-j) for j in range(1,7)])) for i in range(1,7)]
    G=sp.Matrix(6,6,lambda i,j:(mats[i]*mats[j]).trace())
    gal=sp.Matrix(np.column_stack([beta(2*i) for i in range(1,7)]))
    return [-1]*6,gal,mats,sp.Matrix([[m.trace()for m in mats]]),G

def multiplication(mats,x):
    return sum((m*int(v) for m,v in zip(mats,x)),sp.zeros(6))

@lru_cache(None)
def uniformizer(a,b,ell):
    one,g,m,_,_=data(a,b)
    e=(2 if a%ell==0 else 1)*(3 if b%ell==0 else 1)
    if (a,b,ell)==(13,13,13):
        # In the real cyclotomic field use 2-zeta_13-zeta_13^{-1}.
        x=2*sp.Matrix(one)-sp.eye(6)[:,0]
        z=multiplication(m,x)
        assert z.det()==13 and all(v.q==1 for v in z.inv()*g*z)
        return z
    for v in product(range(-2,3),repeat=3 if e==3 else 6):
        x=v+(0,0,0) if e==3 else v
        z=multiplication(m,x)
        if abs(z.det())==ell**(6//e) and all(v.q==1 for v in z.inv()*g*z):
            return z
    raise ValueError(('no uniformizer',a,b,ell))

@lru_cache(None)
def split_forms(a,b,q):
    one,g,mats,_,_=data(a,b)
    for rr in range(1,8):
        z=sum((M*(i+1)**rr for i,M in enumerate(mats)),sp.zeros(6))
        v=sp.Matrix(one); cols=[]
        for j in range(6):cols.append(v);v=z*v
        base=sp.Matrix.hstack(*cols)
        if int(base.det())%q:break
    else:raise ValueError(('primitive element',a,b,q))
    coeff=list(map(int,z.charpoly().all_coeffs()))
    roots=[]
    for j in range(q):
        val=0
        for y in coeff:val=(j*val+y)%q
        if val==0:roots.append(j)
    assert len(roots)==6
    A=sp.Matrix([[pow(r,i,q) for i in range(6)] for r in roots])*base.inv_mod(q)
    A=A.applyfunc(lambda v:v%q)
    assert (A*sp.Matrix(one)).applyfunc(lambda v:v%q)==sp.ones(6,1)
    for i,M in enumerate(mats):
        assert (A*M-sp.diag(*list(A[:,i]))*A).applyfunc(lambda v:v%q)==sp.zeros(6)
    return np.array(A,dtype=np.int64)

def bins(maximum):
    d=6
    while d<=maximum:
        dp=d+max(1,d//25)
        yield d,min(dp,maximum+1)
        d=dp

def candidates(cap):
    A=[(5,[7,9,13,19,31,37,43]),(8,[7,9,13,19,31,37,43]),(13,[7,9,13]),(17,[7,9,13]),
       *((a,[7,9]) for a in [29,37,40,41]),(65,[7,13]),(104,[7,13]),
       *((a,[7]) for a in [53,61,73,85,89,97,101,109,136])]
    out=[]
    for a,bs in A:
        for b in bs:
            c=lcm(a,b);disc=a*b**2*c**2;qs=[c,b,a,b,c]
            V=sum(F(1,q) for q in qs);single=(1-sum(upper_sqrt(F(1,q)) for q in qs))/6
            M1=(1-upper_sqrt(F(3,c))-upper_sqrt(F(1,b)))/3
            M2=(1-upper_sqrt(F(1,c))-upper_sqrt(F(1,b))-upper_sqrt(F(1,a)))/3
            M3=(1-2*upper_sqrt(F(1,b)))/3
            bound=0
            for d,dp in bins(cap if single<=0 else int(1/single)+1):
                lo,hi=F(1,dp),F(1,d);t=1-hi; v=(1+V)/6
                if t*t>5*v:continue
                low=[lo]+sorted(max(lo,y-hi)for y in (M1,M2,M3,M2,M1))
                for j in range(1,6):
                    low[j]=max(low[j],(1-upper_sqrt(V*F(5-j,j+1)))/6,
                               (t-upper_sqrt(F(5-j,j)*(5*v-t*t)))/5)
                if sum(low)<=1:bound=max(bound,int(1/(prod(low[:-1])*(1-sum(low[:-1])))))
            for h in range(1,isqrt(bound//disc)+1):
                n=disc*h*h
                if n%2:continue
                for ell,v in sp.factorint(n).items():
                    e=(2 if a%ell==0 else 1)*(3 if b%ell==0 else 1)
                    if v%(6//e):break
                else:out.append((a,b,h))
    return out

def solve(args,independent_filter=None):
    a,b,h=args;c=lcm(a,b);n=a*b*b*c*c*h*h
    one,g,mats,tau,G=data(a,b);gam=sp.eye(6)
    for ell,vh in sp.factorint(h).items():
        gam*=ell**(vh//3); rem=vh%3
        if rem:
            e=(2 if a%ell==0 else 1)*(3 if b%ell==0 else 1)
            assert (rem*e)%3==0
            gam*=uniformizer(a,b,ell)**(rem*e//3)
    assert abs(gam.det())==h*h
    P=gam.inv()*G.inv()
    if (a,b)==(13,13):
        # Replace a skew principal-ideal basis by a unimodularly equivalent lattice.
        # This changes no trace-one point or norm.
        denominator=lcm(*[int(x.q) for x in P])
        rows=(P*denominator).applyfunc(int).T
        reduced,transform=rows.lll_transform()
        assert abs(transform.det())==1 and transform*rows==reduced
        P=reduced.T/denominator
    Q=P.T*G*P;t=tau*P
    s=lcm(*[int(y.q)for y in t]);t=[int(y*s) for y in t]
    V=sp.Rational(2,c)+sp.Rational(2,b)+sp.Rational(1,a);v=(1+V)/6
    den=lcm(*[int(y.q)for y in P]);H=P*den;target=F(den**6,n);assert target.denominator==1
    qs=[];modforms=[]
    for i in range(1,100):
        q=c*i+1
        if not sp.isprime(q) or den%q==0:continue
        E=split_forms(a,b,q);modforms.append((E@np.array(H.applyfunc(lambda y:y%q),dtype=np.int64))%q);qs.append(q)
        if len(qs)==4:break
    assert len(qs)==4
    Hmod=np.array(H.applyfunc(lambda z:z%251),dtype=np.int64)
    cnt=[0,0,0,0];en=points(Q,t,s,v)
    while True:
        batch=list(islice(en,1500))
        if not batch:break
        cnt[0]+=len(batch);B=np.array(batch,dtype=np.int64)
        if independent_filter is not None:
            B=independent_filter(a,b,251,B,Hmod,int(target)%251)
        for q,M in ([] if independent_filter is not None else zip(qs,modforms)):
            Vq=(B%q)@M.T%q;norm=Vq[:,0]
            for j in range(1,6):norm=(norm*Vq[:,j])%q
            B=B[norm==int(target)%q]
            if not len(B):break
        for yy in B:
            x=H*sp.Matrix(yy);z=multiplication(mats,x)
            if z.det()!=target:continue
            cnt[1]+=1
            if any(g**i*x==x for i in (1,2,3)):continue
            C=[(x.T*G*g**i*x)[0]/den**2 for i in range(4)]
            print("norm orbit witness",args,tuple(C),flush=True)
            if C[0]+C[1]-C[2]-C[3]>F(1,c) or C[0]-C[1]-C[2]+C[3]>F(1,b) or C[0]-2*C[1]+2*C[2]-C[3]>F(1,a):continue
            cnt[2]+=1
            p=z/den
            if any(p.charpoly().all_coeffs()[k]*(-1)**k<=0 for k in range(7)):continue
            cnt[3]+=1;print('survivor',args, tuple(x),den,flush=True)
    print('census',args,tuple(cnt),flush=True)
    return tuple(cnt)

def check_certificate(triples, counts):
    from pathlib import Path
    source=Path(__file__).with_name("fieldsolve_counts.txt")
    rows=[tuple(map(int,line.split())) for line in source.read_text().splitlines()[1:]]
    expected={row[:3]:row[3:] for row in rows}
    assert len(expected)==131
    for triple,count in zip(triples,counts):
        assert count==expected[triple], (triple,count,expected[triple])

if __name__=='__main__':
    import concurrent.futures
    cap=int(sys.argv[1]) if len(sys.argv)>1 else 10**8
    A=candidates(cap)
    print(len(A),'triples',A,flush=True)
    if len(sys.argv)>2:A=A[int(sys.argv[2]):]
    with concurrent.futures.ProcessPoolExecutor(max_workers=4) as pool:
        counts=list(pool.map(solve,A))
    if cap==10**8:
        check_certificate(A,counts)
    total=tuple(map(sum,zip(*counts)))
    print('totals',len(A),total,flush=True)
    if cap in (10**6,10**7,10**8) and len(sys.argv)<=2:
        expected={10**6:(44,538798),10**7:(77,8273575),10**8:(131,81451541)}[cap]
        assert (len(A),total[0])==expected and total[1:]==(12,0,0)
    else:
        assert total[-1]==0
