"""§5.4 rational orbits, subrings and simultaneous S forms.
Reconstruct R_i directly as nonnegative objects, instead of ranging
the unknown S entries. Certify each rational idempotent by showing
the existence of an element without an integer eigenvalue on the block.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from integral_tables import *
def split(N,d,p):
    D=p[-1]
    C=[[sum(dot(x,y) for x,y in zip(A,B)) for B in N] for A in N]
    u=tuple(orig.orbits(p,C,N,d))
    B=((D,1),)+tuple(z[0] for z in u)
    W=(d,)+tuple(z[1] for z in u)
    assert sorted(f for f,m in B for _ in range(m))==list(p)
    assert all(dot(x,y)==(prod(B[i]) if i==j else 0) for i,x in enumerate(W) for j,y in enumerate(W))
    assert all(sum(x[k]*(D//f) for (f,m),x in zip(B,W))==D*int(k==0) for k in I)
    for (f,m),w in zip(B,W):
        # N(w)/f a rank m rational projector; tr(N(X)N(w)/f)=w_X.
        P=[[sum(w[h]*N[h][i][j] for h in I) for j in I] for i in I]
        assert w[0]==m and 1<=m<=3
        assert all(P[i][j]==P[j][i] and dot(P[i],P[j])==f*P[i][j] for i,j in product(I,repeat=2))
        assert all(dot(v,w)==f*x for v,x in zip(C,w))
        assert all(sum(dot(a,b) for a,b in zip(P,A))==f*x for x,A in zip(w,N))
        if m==1:continue
        # If split, degree <=3 forces a rational one-dimensional constituent.
        for r in R:
            M=[[dot(a,b) for b in P] for a in N[r]]
            pol=charpoly(M)
            assert not any(pol[:7-m])
            if all(sum(pol[7-m+j]*(f*z)**j for j in range(m+1))
                   for z in range(-d[r],d[r]+1)):break
        else:raise AssertionError((D,m,w))
    return B,W
def subrings(N,s):
    for mask in range(1,63):
        B=[0]+[i for i in R if (mask>>(i-1))&1]
        if all(s[i] in B for i in B) and all(sum(N[i][j])==sum(N[i][j][k] for k in B)
                                          for i,j in product(B,repeat=2)):
            yield tuple(B)
def fixed(N,d):
    out={}
    for i in R:
        if d[i]!=1 or not any(N[i][j][j] for j in I):continue
        z=tuple(range(7))
        p=tuple(a.index(1) for a in N[i])
        for h in range(1,8):
            z=tuple(p[x] for x in z)
            if z==tuple(I):break
        assert h>1 and not z[0]
        out[i]=h
    return out
def possible(i,B,W):
    d=W[0]
    D=B[0][0]
    f,m=B[i]
    y=m*D//f
    tr=list(map(sum,zip(*W)))
    var=sorted(R,key=lambda k:-d[k])
    r=[m]+[0]*6
    def build(k,n):
        if k==len(var):
            if n:return
            v=[]
            for (g,l),w in zip(B,W):
                x,rem=divmod(dot(r,w),l)
                if rem:return
                v.append(x*(D//g))
            if not all(sum(x*t for x,t in zip(v,C))==u*D for C,u in zip(zip(*W),r)):return
            if 2*sum(l*x*x for x,(g,l) in zip(v,B))>m*D*(D+v[i]):return
            yield tuple(v),tuple(r)
            return
        h=var[k]
        for a in range(min(tr[h],n//d[h])+1):
            r[h]=a
            yield from build(k+1,n-a*d[h])
    yield from build(0,y-m)
def form(B,W,h):
    d=W[0]
    D=B[0][0]
    n=len(B)
    a=tuple(k*D//q for q,k in B)
    u={0:(a,(1,0,0,0,0,0,0))}
    allrows={i:list(possible(i,B,W)) for i in range(1,n)}
    def join(choices):
        if not choices:
            yield tuple((u[i][0][1:],u[i][1]) for i in range(1,n))
            return
        i=min(choices,key=lambda k:len(choices[k]))
        for v,r in choices[i]:
            u[i]=v,r
            if all(2*sum(u[j][1][k]*(D//B[j][0]) for j in u)<=
                   (2*D//h[k] if k in h else D*d[k]) for k in R):
                ok={l:[(x,y) for x,y in rec if x[i]*B[i][1]==v[l]*B[l][1]] for l,rec in choices.items() if l!=i}
                if all(ok.values()):yield from join(ok)
            del u[i]
    yield from join(allrows)
def recover(raw):
    num=Counter()
    for D,d,star,p,N in raw:
        assert all(allowed([d[x] for x in S],D) for S in subrings(N,star))
        num['subrings']+=1
        B,W=split(N,d,p)
        h=fixed(N,d)
        assert h==dict(orig.fixed_lines(d,N))
        signs=product(*[((0,) if star[i]!=i else (1,) if i in h or not i else (-1,1)) for i in I])
        if not any(all(dot(w,z)==m for (f,m),w in zip(B,W) if f%2) for z in signs):continue
        num['signs']+=1
        ours=set(form(B,W,h))
        ref=set(orig.admissible_rows(D,d,B[1:],W[1:],h))
        assert ours==ref,(D,ours-ref,ref-ours)
        if ours:num['v']+=1
        n=len(B)
        for v in sorted(ours):
            m=tuple(b for f,b in B)
            f=tuple(a for a,b in B)
            A=[tuple(b*(D//g) for g,b in B)]
            for i,(r,x) in enumerate(v,1):
                A.append(tuple([A[0][i]]+[a*b for a,b in zip(r,m[1:])]))
            U=((1,0,0,0,0,0,0),)+tuple(x[1] for x in v)
            assert all(A[i][j]==A[j][i] for i in range(n) for j in range(n))
            num['S']+=1
            yield (N,h,m,f,W,tuple(A),U,star)
    print('Center',num)
    assert num==Counter(subrings=86,signs=75,v=38,S=92)
if __name__=='__main__':list(recover(run(start())))
