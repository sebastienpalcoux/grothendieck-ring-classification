"""Reconstruct all 17+4 cubic spectra of the rank-seven paper in one pass."""
from collections import Counter
from contextlib import redirect_stdout
from functools import cache
from itertools import product, combinations_with_replacement as cwr
from math import isqrt, prod
import io
import sys

from common import BASE, Q, dot, match, static
from gram import row_systems
sys.path.insert(0,str(BASE/'cubic_certificate'))
import cubic_r23_units as cu
import q_static as st
import q_five_frames as rows

ONE, ZERO = cu.ONE, (0,0,0)
E = [ONE, cu.R, (0,0,1)]
I = range(7)


@cache
def field(c):
    return cu.Field(c)


def spectra():
    for c in (7,9,13,19):
        f = field(c)
        with redirect_stdout(io.StringIO()):
            hs, bound = cu.companions(f) if c!=19 else ([],1)
            zs = list(cu.shapes(f,360,bound))
            second = cu.double(c,zs,hs) if hs else []
            rational = cu.rational(c,zs)
        for z,L,W,M,F in second:
            yield c,z,L,(F,),(W,M)
        for z,L,fs in rational:
            if fs[0]==3 or fs.count(4)>=3:
                continue
            if c==7 and (L in (364,567) or fs==(4,4,7,56)):
                continue
            yield c,z,L,fs,()


@cache
def matrices(c,z,L):
    """Trace matrix and L times its inverse, in the power basis."""
    f = field(c)
    M = [[f.tr(f.mul(z,f.mul(x,y))) for y in E] for x in E]
    def cofactor(i,j):
        a,b = (i+1)%3,(i+2)%3
        u,v = (j+1)%3,(j+2)%3
        return M[a][u]*M[b][v]-M[a][v]*M[b][u]
    d = c*c*f.norm(z)
    assert sum(M[0][j]*cofactor(0,j) for j in range(3))==d
    G = [[L*cofactor(i,j)//d for i in range(3)] for j in range(3)]
    assert all(dot(M[i],G[j])==L*(i==j) for i,j in product(range(3),repeat=2))
    return M,G


def gram(M,x,y):
    return sum(a*dot(b,y) for a,b in zip(x,M))


@cache
def balance(c,z):
    """Use z=pi*b^2. The finite list bound here is checked for every input."""
    f = field(c)
    pi, = (w for w,i,j,h,e in f.rays if h==f.norm(z))
    for i,j in product(range(13),repeat=2):
        b = f.mul(f.power(cu.R,i),f.power(f.S,j))
        if f.mul(pi,f.mul(b,b))==z:
            assert f.norm(b)==1
            return pi,b,f.adj(b)
    raise AssertionError(('missing unit',c,z))


@cache
def columns(c,z,L,t,m):
    """Integral x with tr(Zx)=t and tr(Zx^2)=m, omitting zero."""
    f = field(c)
    pi,b,u = balance(c,z)
    B,G = matrices(c,pi,L)
    lhs = [gram(B,b,e) for e in E]
    i,j,k = sorted(range(3),key=lambda i:(bool(lhs[i]),G[i][i]))
    assert lhs[k]
    caps = [isqrt(G[i][i]*m//L) for i in range(3)]
    out = []
    for x in range(-caps[i],caps[i]+1):
        for y in range(-caps[j],caps[j]+1):
            w,r = divmod(t-x*lhs[i]-y*lhs[j],lhs[k])
            if r or abs(w)>caps[k]:
                continue
            a = [0,0,0]
            a[i],a[j],a[k] = x,y,w
            if gram(B,a,a)==m and tuple(a)!=ZERO:
                out.append(f.mul(tuple(a),u))
    return tuple(out)


def frames(c,z,L,fs,second):
    """Real projector scaled by L, and complementary character data."""
    f = field(c)
    if second:
        W,M = second
        F, = fs
        B,G = matrices(c,W,M)
        full = [r+[0] for r in G]+[[0,0,0,F]]
        e = (1,0,0,1)
        target = [[x-e[i]*e[j] for j,x in enumerate(r)] for i,r in enumerate(full)]
        for Y in row_systems(target):
            a = (ONE,)+tuple(zip(*Y[:3]))
            r = (1,)+Y[3]
            def entry(i,j):
                return L*(i==j)-Q(L*r[i]*r[j],F)-Q(L*gram(B,a[i],a[j]),M)
            yield [[entry(i,j) for j in I] for i in I],((F,0),),((r,),),a
        return
    N = L**3//f.norm(z)
    assert max(fs.count(g) for g in fs)<=3
    for fac in st.fields(fs):
        assert all(g<3 for g,d,h in fac)
        if not st.square(N*prod(fs)*prod(abs(d) for g,d,h in fac if g==2)):
            continue
        sp = rows.specof(fac)
        for fr in rows.frames(sp):
            T = [r for group in fr for r in group]
            def entry(i,j):
                return (i==j)*L-sum(Q(L*x[i]*x[j],dot(x,x)) for x in T)
            yield [[entry(i,j) for j in I] for i in I],sp,fr,None


def dim_rows(c,z,L,P):
    M,_ = matrices(c,z,L)
    pool = [columns(c,z,L,P[0][i],P[i][i]) for i in range(1,7)]
    def extend(a):
        i = len(a)
        if i==7:
            yield a
            return
        for x in pool[i-1]:
            if all(gram(M,x,y)==P[i][j] for j,y in enumerate(a)):
                yield from extend(a+(x,))
    assert M[0][0]==P[0][0]
    yield from extend((ONE,))


def signs(f,z,L,a,sp,fr,second,h):
    def cubic_term(z,L,a,i,j,k):
        return Q(f.tr(f.mul(f.mul(f.mul(z,a[i]),a[j]),a[k])),L)
    en = {}
    for ix in cwr(I,3):
        val = cubic_term(z,L,a,*ix)+static(sp,fr,*ix)
        if second:
            val += cubic_term(*second,h,*ix)
        if val%1:
            return
        en[ix] = int(val)
    yield None  # count integral triples before testing column signs
    for es in product((1,-1),repeat=6):
        e = (1,)+es
        P = {ix:u*prod(e[i] for i in ix) for ix,u in en.items()}
        if min(P.values())<0:
            continue
        def A(*ix):
            return P[tuple(sorted(ix))]
        assert all(sum(A(0,i,j) for j in I)==1 for i in I)
        du = tuple(next(j for j in I if A(0,i,j)) for i in I)
        yield e,P,du


def rational(f,z,L,a,sp,fr,e,P,du,ct):
    dims = [cu.scale(x,b) for x,b in zip(a,e)]
    for trial in product(*[(1,-1) if du[i]==i else (0,) for i in range(1,7)]):
        nu = (1,)+trial
        if any(nu[i]<0 and any(P[tuple(sorted((i,j,du[j])))]%2 for j in I)
               for i in range(1,7)):
            continue
        ct['indicator signs'] += 1
        Y = f.mul(z,tuple(dot(nu,col) for col in zip(*dims)))
        phi = f.sig if f.m%2==0 else lambda x:f.sig(f.sig(x))
        assert all(t%2==0 for t in cu.sub(phi(cu.R),f.U))
        A = f.c*f.variance(cu.add(cu.scale(z,2),phi(Y)))
        B = 4*f.c*f.variance(cu.sub(z,phi(Y)))
        d = 9*L*L-A-B
        if d<0 or d*d<4*A*B:
            continue
        ct['disk'] += 1
        sig = rows.interp(e,nu)
        if any(g%2 and (dot(sig,G[0])!=G[0][0] or r and dot(sig,G[1]))
               for (g,r),G in zip(sp,fr)):
            continue
        raise AssertionError(('surviving rational spectrum',f.c,z,L,e,nu))


def verify():
    stats = {False:Counter(),True:Counter()}
    for c,z,L,fs,second in spectra():
        ct = stats[bool(second)]
        ct['spectra'] += 1
        f = field(c)
        D = tuple(x*L//f.norm(z) for x in f.adj(z))
        assert f.mul(D,z)==(L,0,0)
        for Y,sp,fr,h in frames(c,z,L,fs,second):
            if any(Y[i][i]<=0 for i in I):
                continue
            assert all(x%1==0 for row in Y for x in row)
            P = [[int(x) for x in row] for row in Y]
            ct['frames'] += 1
            for a in dim_rows(c,z,L,P):
                ct['Gram'] += 1
                if second and L==2366:
                    assert f.norm(D)==2366**3 and f.norm(D)%1763==732
                    bad = (10896,-2691,-4849)
                    assert f.norm(bad)==1763 and (bad in a or cu.scale(bad,-1) in a)
                if any(any(y%f.norm(x) for y in f.mul(D,f.adj(x))) for x in a):
                    continue
                ct['Frobenius'] += 1
                for res in signs(f,z,L,a,sp,fr,second,h):
                    if not res:
                        ct['integral'] += 1
                        continue
                    ct['nonnegative'] += 1
                    e,T,du = res
                    if second:
                        assert (c,L)==(7,14)
                        print('Ad12, permutation to the catalogue',match('Ad12',T,du))
                    else:
                        rational(f,z,L,a,sp,fr,e,T,du,ct)
    print('Four rational codegrees',dict(stats[False]))
    print('Second cubic orbit',dict(stats[True]))
    assert stats[False]==dict(spectra=17,frames=507,Gram=1118,Frobenius=430,
                              integral=32,nonnegative=18,disk=3,**{'indicator signs':30})
    assert stats[True]==dict(spectra=4,frames=74,Gram=79,Frobenius=16,
                             integral=1,nonnegative=1)


if __name__=='__main__':
    verify()
