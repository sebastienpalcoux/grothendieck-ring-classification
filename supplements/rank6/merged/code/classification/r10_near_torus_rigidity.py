"""Verify every rigid three-point local system required on once-punctured tori."""
from functools import cache
from itertools import product
from pathlib import Path
import sys
from sympy import Poly, Symbol, cyclotomic_poly
from r10_near_surface_traces import S, tw, Q, mk, roots, mul, plus
from r10_near_real_surfaces import traced

data = {
    (1, 0): [
        (10, "011000010"),
        (2, "101001000"),
        (16, "110111010"),
        (10, "121111101"),
        (18, "211110111"),
    ],
    (1, 1): [
        (9, "11101010001"),
        (8, "44323211211"),
        (10, "55343221212"),
    ],
    (2, 0): [
        (16, "11110000101"),
        (18, "21111110100"),
        (5, "23122111101"),
        (5, "23212110111"),
        (1, "43223111112"),
    ],
    (2, 1): [
        (8, "11011100001"),
        (8, "44233121211"),
        (10, "55433221212"),
    ],
    (3, 0): [
        (8, "11110110000"),
        (8, "44332111212"),
        (10, "55334221212"),
    ],
    (3, 1): [
        (16, "11011010100"),
        (18, "12111100101"),
        (5, "32212111101"),
        (5, "32221110111"),
        (1, "34322121111"),
    ],
    (5, 0): [
        (20, "22112110101"),
        (4, "22121011101"),
        (4, "22211010111"),
        (8, "44332211211"),
    ],
    (5, 1): [
        (4, "22112011101"),
        (4, "22121010111"),
        (20, "22211110101"),
        (8, "44233211211"),
    ],
    (6, 0): [
        (5, "33222110211"),
        (1, "66444322212"),
    ],
    (6, 1): [
        (3, "33222210111"),
        (3, "54333121212"),
    ],
    (12, 0): [
        (3, "33222211101"),
        (3, "45333121212"),
    ],
    (12, 1): [
        (5, "33222111201"),
        (1, "66444321222"),
    ],
}

# Coefficients of Q(zeta_30) and integral sums of powers of zeta_360 in one field.
x = Symbol('x')
phi = Poly(cyclotomic_poly(360, x), x)
@cache
def root(v):
    return Poly(x**(v % 360), x).rem(phi)

def lift(v):
    return sum(c*root(12*i) for i,c in enumerate(v[:8])) / v[8]

def root_vector(parts):
    n = sum(parts[0]); sizes = [n]; edges = []
    for col in parts:
        prev = 0; tail = n
        for m in col[:-1]:
            tail -= m; cur = len(sizes); sizes.append(tail)
            edges.append((prev,cur)); prev = cur
    return sizes,edges

def positive_real_root(parts):
    sizes,edges = root_vector(parts)
    while sum(sizes)>1:
        d=[2*k for k in sizes]
        for i,j in edges:
            d[i]-=sizes[j];d[j]-=sizes[i]
        i=next((i for i,v in enumerate(d) if v>0 and sizes[i]>=v),None)
        if i is None:return False
        sizes[i]-=d[i]
    return sum(sizes)==1

def integral_splits(cols,angles):
    n = sum(cols[0]); v = sum(cols,()); candidates=[]
    # A positive root of central rank h has squared length zero or two.
    # Each branch row has sum h. Its entries are nonnegative for h>0 by
    # the nearest-integer lower bound below. Rank-zero roots are consecutive
    # strings along one arm, ruled out by the distinct eigenvalues.
    for h in range(1,n):
        for i,c in enumerate(cols):
            # A negative entry implies that one entry is <= -1. The best possible
            # remaining entries have total >= h+1, minimizing at that total.
            lens=[len(s) for s in cols]
            def msq(total,l):return (l-total%l)*(total//l)**2+(total%l)*(total//l+1)**2
            assert 1+msq(h+1,len(c)-1)+sum(msq(h,l) for j,l in enumerate(lens) if j!=i)>h*h+2
        lists=[[u for u in product(*(range(min(h,t)+1) for t in c)) if sum(u)==h] for c in cols]
        for cc in product(*lists):
            u=sum(cc,());norm=sum(t*t for t in u)-h*h
            if norm in (0,2) and sum(a*b for a,b in zip(u,sum(angles,())))%360==0:candidates.append(u)
    @cache
    def decomposes(v,i):
        if not any(v):return True
        if i==len(candidates):return False
        r=candidates[i]
        if all(a<=b for a,b in zip(r,v)) and decomposes(tuple(b-a for a,b in zip(r,v)),i):return True
        return decomposes(v,i+1)
    return decomposes(v,0)

def verify():
    s = Path(__file__).resolve().parent/'source'/'classification'
    if s.is_dir():sys.path.insert(0,str(s))
    from verify_near_three_channels import fusion as N
    values=sorted(set(tw));sig=[[4,4,2],[2,2,2,2],[6,3,2],[3,3,3]]
    @cache
    def ind(j,z):
        return plus(mul(mul(S[z][a],S[0][b]),mul(roots[2*(tw[a]-tw[b])%30],mk([N[a][b][j]]))) for a,b in product(range(18),repeat=2))
    for z in [1,2,3,5,6,12]:
        d=tw[z];total=[0,0,0,0]
        dims=[N[j][j][z] for j in range(18)]
        traceH=[lift(mul(ind(j,0),ind(j,z)))*root(6*d).as_expr() for j in range(18)]
        traceH=[Poly(val,x).rem(phi).as_expr() for val in traceH]
        for sg in [0,1]:
            sector=[(n+(-1)**sg*h)/2 for n,h in zip(dims,traceH)]
            assert all(v.is_Integer and v>=0 for v in sector)
            mt=[sum(n for n,t in zip(sector,tw) if t==e) for e in values]
            ts=[e for e,m in zip(values,mt) if m];mt=[m for m in mt if m]
            angles=((90*sg,180+90*sg),tuple((-60*(sg+2*i))%360 for i in range(3)),tuple((d-12*e)%360 for e in ts))
            listed=[]
            for mult,v in data[z,sg]:
                v=tuple(map(int,v));c=(v[:2],v[2:5],v[5:]);n=sum(c[0]);assert all(sum(l)==n for l in c)
                assert sum(i*i for i in v)==n*n+2 and sum(i*j for i,j in zip(v,sum(angles,())))%360==0
                assert positive_real_root(c) and not integral_splits(c,angles)
                listed.append((mult,n,v))
            for i,(_,n,v) in enumerate(listed):
                for _,m,w in listed[:i]:assert sum(a*b for a,b in zip(v,w))==n*m
            sums=tuple(sum(m*v[j] for m,n,v in listed) for j in range(len(sum(angles,()))));assert list(sums[5:])==mt
            for i,(off,angles_raw) in enumerate([(0,[a+3*d for a in angles[0]]),(0,[2*a+6*d for a in angles[0]]),(2,[-a+2*d for a in angles[1]]),(2,[-2*a+4*d for a in angles[1]])]):
                total[i]+=sum(k*root(a).as_expr() for a,k in zip(angles_raw,sums[off:]))
        for D,s1 in zip(total,sig):
            raw=traced(0,tuple((Q(1,n),z if i==0 else 0) for i,n in enumerate(s1)))
            assert Poly(D-lift(raw),x).rem(phi).is_zero
    print('Verified both central sectors for every nonvacuum handle colour, up to reflection and cubic permutation, in concert with the once-U certificate.')
if __name__=='__main__':verify()
