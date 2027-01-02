"""Independent §16.5 spheres, projections, heights, signs and Fourier tests.
Also drop both special Klein tests. Find the cases left by this relaxation.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from multi_prefix import *
from itertools import combinations_with_replacement as combinations_r
support=((1,-1,0,0,0,0,0),(0,0,1,-1,0,0,0))
def reduce4(v):return (v[2],*v[4:])
@cache
def rows(fs,e,G):
    if not e:
        f,h,k=fs
        X=(f,h,k)
        first=(1,1,1)
    else:
        f=sum(fs)-2*G
        X=(2*G//abs(e),2*G,f)
        first=(0,2,1)
    ans=set()
    for x in pe.sphere(support,X[0],first[0]):
        if list(x[4:])!=sorted(x[4:]):continue
        if e<0 and (x[2] or x[5] or x[4]+x[6]):continue
        for y in pe.sphere(support+(x,),X[1],first[1]):
            if list(zip(x,y))[4:]!=sorted(zip(x[4:],y[4:])):continue
            if e and any((j-e*k)%2 for j,k in zip(y,x)):continue
            if e<0 and y[4]!=y[6]:continue
            for z in pe.sphere(support+(x,y),X[2],first[2]):
                w=list(zip(x,y,z))[4:]
                if w!=sorted(w):continue
                a=(x,y,z) if not e else (z,y,x)
                ans.add(a)
    return sorted(ans)
def descend(fs,e,G,a):
    g=fs if not e else (sum(fs)-2*G,G,G)
    return tuple(zip(g,map(reduce4,a)))
TRI=tuple(combinations_r(range(4),3))
@cache
def build(fs,e,G):
    frames=set(descend(fs,e,G,u) for u in rows(fs,e,G))
    other=set(m.frames(fs,e,G))
    assert frames==other,(fs,e,G,frames-other,other-frames)
    answer={}
    for A in rows(fs,e,G):
        fr=descend(fs,e,G,A)
        # Projection on the orthogonal complement of the two differences
        # and three auxiliary rational directions.
        H,V,s=geometry((),support+A)
        if min(V)<0:V=tuple(-x for x in V)
        if min(V)<0:continue
        assert s==s_mass(fs) and V[0]==V[1]==0
        B=dot(V,V)
        Delta=B/s
        if Delta%1 or (16*prod(fs))%Delta or lcm(*fs,4)**2%Delta:continue
        if any(not v and (a%1 or a<1 or (i>3 and a%2)) for i,(a,v) in enumerate(zip(H,V))):continue
        # Interpolate at formal height zero, extracting the trace
        # via quadratic arithmetic even in the split case.
        w,vals=pe.layer(-1,V,H,s,None)
        v=reduce4(V)
        if e:
            P=[(Q(x,2),Q(y,2)) for x,y in zip(A[1],A[2])]
            w,T=pe.Ring(e).layer(P,(G,0))
            aux=[A[0]]
            for k,b in T.items():vals[k]+=b
        else:aux=A
        for row in aux:
            for i,j,k in vals:vals[i,j,k]+=Q(row[i]*row[j]*row[k],dot(row,row))
        coeff={}
        for t in TRI:
            i,j,k=[(2,4,5,6)[r] for r in t]
            coeff[t]=vals[i,j,k],prod(v[a] for a in t)/(s*B)
        if any(not y and x<0 for x,y in coeff.values()):continue
        # Pick a largest denominator, solve just this congruence,
        # then exhaust all its lifts to the proven period.
        g=(s*B).numerator
        x,y=max(coeff.values(),key=lambda w:w[1].denominator)
        L=y.denominator
        assert g%L==0
        if (L*x)%1:continue
        J=(-int(x*L)*pow(y.numerator,-1,L))%L
        cls=[j for j in range(J,g,L) if all((x+j*y)%1==0 for x,y in coeff.values())]
        if not cls:continue
        r,=cls
        star=(0,3,2,1) if e<0 else tuple(range(4))
        for j in (r,r+g):
            choices=[]
            for a in range(4):
                if star[a]!=a:choices.append((0,));continue
                opt=[1]
                if a==0:opt+=[0]
                if a or v[a] or H[2]!=1:opt+=[-1]
                choices.append(opt)
            for z in product(*choices):
                E=(1,1,z[0],*z)
                if any(dot(E,x)!=1 for x in aux if dot(x,x)%2):continue
                if e and G%2 and (dot(E,A[1])!=2 or dot(E,A[2])):continue
                if any(z[a]<0 and (x+j*y)%2 for a,b in product(range(4),repeat=2)
                    for x,y in [coeff[tuple(sorted((a,b,star[b])))]]):continue
                q=s*dot(E,H)
                ys=tuple((dot(x,x),Q(dot(E,x),dot(x,x))) for x in aux)
                budget=1-q*q-2*sum(y*y for f,y in ys)
                if e:budget-=Q(dot(E,A[1]),G)**2
                if budget>=0:answer[fr,j,z]=H,V,q,ys,budget,2*g,coeff
    base={(fr,j,z):(h,v,q,tuple(ys),u,d,co) for j,d,co,v,h,N,z,q,R,fr,ys,u in m.lines(fs,e,G)}
    simple={k:(reduce4(h),reduce4(v),q,ys,u,d,co) for k,(h,v,q,ys,u,d,co) in answer.items()}
    assert simple==base,(fs,e,G,len(simple),len(base))
    return answer
def admit(t,fs,h,v,z,q,ys,R):
    s=s_mass(fs)
    if fs[0]==4 and (v[2] or h[2]!=1 or z[0]!=1):return False
    tag=t[0]
    # Cauchy form before solving for Q.
    w=int(tag=='M')
    p=Q(1,2+w)
    z0=0 if tag=='A' else Q(4,t[4]**2) if w else 2*s*s
    M=2-2*s*s-4*sum(Q(1,x*x) for x in (4,4,*fs))-p-z0
    a=1-s-p
    if M<=0 or (q-1+4*a)*M<4*a*a:return False
    if tag=='A':
        return any(f==t[1] and g==t[2] and 2*x+y==0
                   for (f,x),(g,y) in permutations(ys,2))
    if tag=='M':return z[0]!=0 and any(f==t[3] and 2*(q-1+x)**2<=R for f,x in ys)
    if tag=='R' and not v[2] and h[2]==1 and any(x%4 for x in t[4:]):return False
    return (q-1)**2<=R
def tests(c,s,t,q,V,z,j,T):
    orient=1 if c%8==5 else -1
    for a,b in ([(0,1),(2*orient,2),(4*orient,3)] if c%2 else [(0,2),(-2,2),(2,2)]):
        if T:
            J=j/s
            correction=2*dot(V,(1,1,z[0],*z))/(J*dot(V,V))
            sq=(q+a*s-correction)**2*Q(T-2,T+2)
        else:sq=max(0,abs(q+a*s)-Q(1,10**5))**2
        cap=Q(b*b,c)-sq
        if cap<0:return False
        if t[0]=='K':
            Tb=trace(least(c),t[5])
            r=7 if T==Tb else 16
            if not two_roots(1-q-abs(a)*s,cap,4*r*s/Tb):return False
    return True
def eligible(c,p,t,F,s):
    for n in range(1,32):
        if n%2!=p or (t[0]=='K' and n<t[5]):continue
        T=trace(least(c),n)
        if (T-2)%lcm(4,*t[1:4]) or c*s*s*(T-2)>T+2:continue
        C2=Q(T+2,basic(c) if p else 1)
        if (C2/(s*F)**2)%1:continue
        yield n,T
def sweep():
    raw=run_prefix()
    cv=set()
    res=Counter()
    output=[]
    high=[]
    for t,c,p,n0,F,(r,e,G) in raw:
        fs=tuple(sorted(t[1:4]))
        s=s_mass(fs)
        if r==3:
            price=min(s/trace(least(c),min(n0,80)),Q(2,lcm(*fs,4)**2)/s)
            assert 1-Q(3,G)>interval(c,(4,4,*fs),s,s,price,7)[1] and G%2
            cv.add(G)
            continue
        if r==1:e=0
        idx=list(eligible(c,p,t,F,s))
        assert [a for a,b in idx]==list(m.indices(t,c,p,s,F))
        for (fr,r0,z),(h,v,q,ys,rem,d,co) in build(fs,e,G).items():
            if not admit(t,fs,h,v,z,q,ys,rem):continue
            keep=fs[0]!=4 or t[0]=='A' or q>=Q(3,5)
            if keep:res[t[0]]+=1
            data=t,fs,c,e,z,h,v,fr,s,q
            if tests(c,s,t,q,v,z,0,0):
                assert not keep
                high.append(data)
            for n,T in idx:
                j2=Q(T-2,dot(v,v))*s
                j=isqrt(int(j2))
                if not j2==j*j or (j-r0)%d or any(x+y*j<0 for x,y in co.values()):continue
                if not tests(c,s,t,q,v,z,j,T):continue
                J=j/s
                R=pe.Ring(J*J+4/(s*dot(v,v)))
                dims=[(a+b*J/2,Q(b,2)) for a,b in zip(h,v)]
                if dims[2][0]%1 or R.norm(dims[2])%2!=1:continue
                if any(a[0]%1 or R.norm(a)%4 for a in dims[4:]):continue
                if keep:
                    if fs[0]==4:
                        assert sum(not (a[0]%2 or R.norm(a)%16) for a in dims[4:])<2
                    else:
                        res[t[0]+'!']+=1
                        m.final_row(t,fs,c,n,j,e,fr,reduce4(v),reduce4(h),z)
                output.append((data,n,j))
    print('Cubic cases',sorted(cv),'frame types',build.cache_info().currsize)
    print('Heights and indicators',res)
    print('Index records with both special Klein tests off',Counter(u[1] for u,n,j in output))
    print('High-index records with both special Klein tests off',Counter(u[0] for u in high))
    assert cv=={7,13}
    assert res==Counter({'M':491,'R':1756,'K':534,'R!':15,'K!':13})
    assert len(output)==53 and len(high)==24
    return output,high
if __name__=='__main__':sweep()
