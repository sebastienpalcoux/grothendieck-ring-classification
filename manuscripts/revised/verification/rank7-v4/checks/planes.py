"""Independent test of mixed-plane recovery from the dimension polynomials.

Keep only the plane, then reconstruct a list of *rational* j by choosing
one coordinate.  No complementary characters, fusion tensors, sign choices
or bounds on the height enter the search.  The known height is consulted
only at the final containment assertion.
"""
import json
import sys
from math import gcd,isqrt
from common import BASE, Q, dot
from division import squared_divisors, tests


def candidates(a,v,s):
    B=dot(v,v)
    G=tuple(B*x*x+y*y/s for x,y in zip(a,v))
    assert all(0<g<=B/s and g%1==0 for g in G)
    ix=[i for i in range(7) if a[i]*v[i]]
    if not ix:
        return G,(),None
    i=min(ix,key=G.__getitem__)
    good=[]
    for n in squared_divisors(G[i]):
        for sign in (1,-1):
            j=s*(sign*n-a[i]**2+v[i]**2/(s*B))/(a[i]*v[i])
            if j<=0 or not tests(a,v,s,j):
                continue
            # Frobenius quotients checked by tests. Require Perron domination
            # and the norm-divisor test for every coordinate as a precaution.
            if any(2*x+y*j/s<0 or g*g%(x*x+x*y*j/s-y*y/(s*B))
                   for x,y,g in zip(a,v,G)):
                continue
            good.append(j)
    return G,(i,),sorted(good)


def seq(row):
    return ','.join(map(str,row))


def verify(tsv=False):
    if tsv:
        print('row','id','s','B','Delta','v','a','G','selected_index','admissible_j',
              'catalogue_j','T','Tr_D','N_D',sep='\t')
    seen=[]
    for r in json.loads((BASE/'realized_rings.json').read_text())['rings']:
        f=r['global_FPdim_minpoly']
        if len(f)!=3:
            continue
        simple=r['simple_FPdim_minpolys']
        if max(map(len,simple))!=3:
            assert r['number'] in (8,9) and max(map(len,simple))==5
            continue
        tr=[-p[1]*(2 if len(p)==2 else 1) for p in simple]
        disc=[0 if len(p)==2 else p[1]**2-4*p[2] for p in simple]
        # All quadratic entries use the larger root by Perron domination.
        z=gcd(*disc)
        v=[isqrt(u//z) for u in disc]
        assert gcd(*v)==1 and [z*y*y for y in v]==disc
        B=dot(v,v)
        t=Q(dot(tr,v),B)
        a=[(p-t*y)/2 for p,y in zip(tr,v)]
        s=1/dot(a,a)
        assert s==Q(-f[1],f[2]) and not dot(a,v)
        assert (t*t-z)*s*B==-4
        j=s*t
        T=2+B*j*j/s
        assert T%1==0 and (T+2)*f[2]==f[1]**2
        G,at,result=candidates(a,v,s)
        if at:
            assert result==[j] and j<=(B/s)**2
        seen.append((r['number'],bool(at)))
        print(r['number'],r['id'],s,B,B/s,seq(v),seq(a),seq(G),
              at[0] if at else '-',seq(result) if at else 'disjoint',j,T,-f[1],f[2],sep='\t')
    assert seen==[(21,True),(29,False),(30,True),(31,True),(32,False),(33,True)]


if __name__=='__main__':
    verify('--tsv' in sys.argv)
