"""Independent ratio-first coverage of §10.5 before height or scale tests.
Construct the ray of 1/W from the reciprocal ratios then invert projectively.
Compare primitive representatives and their norms with the paper.
"""
from quartic_fields import *
from itertools import product
from collections import defaultdict
from hashlib import sha256
import quartic_r23_dimensions as target

def mult16(K,x,y):return div(K.mul(x,y),16)
def adj(K,x):
    w=K.move(x)
    return K.mul(conj(x),K.mul(w,conj(w)))
def primitive(K,Y):
    # Start from the inverse. Normalization is by the traces of exterior
    # powers, with no call to the characteristic polynomial in the archive.
    X=adj(K,Y)
    X=div(X,gcd(*X))
    assert X[0]>0
    u=adj(K,X)
    t=4*X[0]
    n=K.mul(u,X)
    assert not any(n[1:]) and n[0]>0
    terms=t,t*t//2-2*sum(d*x*x for d,x in zip(K.diag,X)),4*u[0],n[0]
    N=min(4,min(((x&-x).bit_length()-1)//i for i,x in enumerate(terms,1) if x))
    return tuple(x<<(4-N) for x in X),n[0]>>(4*N)
def ratios(d,P,T):
    # For trace x use x-1 <= r <= x and the inverse inequalities.
    # Store bounds L/M <= r <= A/B as positive pairs.
    for x,b,u,v,m in quadratic(d,P*T,T):
        low,high=((x-1,1),(x,1)) if b==1 else ((1,x),(1,x-1))
        yield low,high,(u,v),m
def box(K,P,S,T,cheap):
    s=20 if cheap and K.ds[1]>=13 else T
    L=tuple(defaultdict(list) for _ in K.ds)
    for table,d in zip(L,K.ds):
        for lo,hi,p,m in ratios(d,P,T):
            table[m].append((lo,hi,p))
    for m in set(L[0]).intersection(L[1],L[2]):
        # Fix the two whose ratio has the special bound.
        for ((n1,d1),(n2,d2),b),((n3,d3),(n4,d4),c) in product(L[1][m],L[2][m]):
            if n1*d4>s*s*n4*d1 or n3*d2>s*s*n2*d3:continue
            for (n,d),(q,r),a in L[0][m]:
                if n*d2>T*T*n2*d or n*d4>T*T*n4*d:continue
                if n1*r>T*T*q*d1 or n3*r>T*T*q*d3:continue
                # There is a single large exception: every possible
                # denominator should have at least two ratios <= S^2.
                ll=((n,d),(n1,d1),(n3,d3))
                if S<T and any(sum(z*B<=S*S*A*w for z,w in ll)<2
                              for A,B in ((q,r),(n2,d2),(n4,d4))):continue
                # Tr(W)/W=1+sum_{i<j} B_i' B_j'/m by pairing the other
                # three embeddings. Here (u,v) encodes twice B_i.
                u,v=a;w,y=b;g,h=c
                z=K.z
                D,E,F=K.ds
                Q=(4*m+u*w+u*g+w*g,
                   -v*(w+g)+y*h*(z//D),
                   -y*(u+g)+v*h*(z//E),
                   -h*(u+w)+v*y*(z//F))
                yield primitive(K,Q)
def half(K,w):
    # Bounds on log2(w), from its trace with the inverse. At identity use 0.
    direction=signR(K,w)
    if not direction:return 0,0
    v=floorQ(w[0],w[1],K.d,8)
    low=(v-1).bit_length()-1
    hi=v.bit_length()
    return (low,hi) if direction>0 else (-hi,-low)
def relative(K,P,T,short):
    # Wider integer box, computed independently. For a nonidentity R,
    # R>1 and 1/short <= sigma R <= short. First test both logarithms.
    U=cat(K)
    low=half(K,U)[0]
    assert low>=1
    W=(P*T).bit_length()//low+1
    one=(16,0,0,0)
    powers={0:one}
    for k in range(1,W+1):
        t=mult16(K,powers[k-1],U)
        powers[k]=t
        powers[-k]=conj(t)
    data=[(x,half(K,x),half(K,K.move(x))) for x in powers.values()]
    for a,(i,I),(j,J) in data:
        for b,(k,H),(l,L) in data:
            if I+L<0 or i+l>P.bit_length():continue
            if j-H>short.bit_length() or J-k < -short.bit_length():continue
            R=mult16(K,a,K.move(b))
            if signR(K,R)<0:continue
            x,y=R[:2]
            t=floorQ(x,y,K.d,8)
            w=floorQ(x,-y,K.d,8)
            if t>P+1 or w>short+1:continue
            yield R,t,w
def cyclic(K,P,S,T,cheap):
    t=200 if cheap and K.ds[1] not in (16,20) else T
    d=K.d
    qq=list(ratios(d,P,T))
    for R,h,k in relative(K,P,T,t):
        x,y=R[:2]
        g,j=2*x+32,2*y
        for (l,r),(a,b),(u,v),m in qq:
            # r R_*/R between S^-2 and T^2. Upper S^2 unless R_* <= S.
            if S*S*a*(k+1)<b*(h-1):continue
            if l*(k-1)>r*(h+1)*(T*T if k<=S+1 else S*S):continue
            # G=2+R+1/R. The ratio of C=B'G to C' is the square of
            # (p+jp)/sigma(p+jp) with p=1/W. Hence N(C) must be square.
            A=g*u-d*j*v
            B=j*u-g*v
            M=A*A-d*B*B
            w=isqrt(M)
            if w*w!=M:continue
            # p is proportional over Q to (C+sqrt(N(C)))(1+1/R)/G.
            E=K.mul((A+w,B,0,0),(g,-j,0,0))
            q=K.mul(E,(16+x,y,-R[2],-R[3]))
            yield primitive(K,q)
def required(K,P,S,T,cheap):
    return (cyclic if K.cyc else box)(K,P,S,T,cheap)
def compare(ds,P,S,T,cheap,stats):
    K=Model(ds)
    paper=original.Field(ds)
    got=set(required(K,P,S,T,cheap))
    ref=set(original.rays(paper,P,S,T,cheap))
    assert got<=ref,(ds,P,'Missing from paper',len(got-ref),next(iter(got-ref)))
    # A tighter lower and upper bound on the quadratic ratios eliminates
    # some of the outward extension, without removing an admissible ray.
    stats['ours',K.cyc]+=len(got)
    stats['paper',K.cyc]+=len(ref)
    return ref
def check():
    P=10**93
    cnt=Counter()
    digest=sha256()
    for ds in fields():
        R=compare(ds,P,500,10**6 if ds[0]<=12 else 500,True,cnt)
        for x in sorted(R):
            digest.update((repr((ds,x))+'\n').encode())
    print('Ray counts, False biquadratic and True cyclic',dict(cnt))
    print('Ordered source rays',digest.hexdigest())
    assert cnt['paper',False]==164947 and cnt['paper',True]==73204
if __name__=='__main__':check()
