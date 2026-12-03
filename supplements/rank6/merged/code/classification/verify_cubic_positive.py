"""Exact bootstrap and modeled character fields for the cubic pseudo-unitarity theorem."""
from fractions import Fraction as F
from pathlib import Path
import json
import sympy as sp


def bootstrap():
    delta=F(1,3500)
    bounds=[(F(1,24),F(34,5)),(F(1,75),F(39,10)),
            (F(1,200),F(33,10)),(F(1,320),F(16,5))]
    for i,(eps,ratio) in enumerate(bounds):
        mass=1-3*(delta+eps)
        r2=F(5,6)*(F(1,7)-mass**2/8)
        assert eps+mass/4>0 and (eps+mass/4)**2>r2
        right=ratio*eps-delta+(ratio-1)*mass/4
        assert right>0 and right**2>(ratio+1)**2*r2
        if i+1<len(bounds):
            assert delta*ratio**2<bounds[i+1][0]


def modeled():
    base=Path(__file__).resolve().parent
    data=next(p/'rank6_atlas_crosswalk.json' for p in (base,*base.parents)
              if (p/'rank6_atlas_crosswalk.json').is_file())
    tables=json.loads(data.read_text())
    x=sp.Symbol('x')
    actual={}
    for r in tables['modeled']+tables['unresolved']:
        matrices=[sp.Matrix(m) for m in r['N']]
        gram=sum((m*m.T for m in matrices),sp.zeros(6))
        fs=gram.charpoly(x).as_poly().factor_list()[1]
        intervals=[(u,f) for f,_ in fs for u,_ in f.intervals(eps=sp.Rational(1,10**8))]
        (lo,hi),f=max(intervals,key=lambda p:p[0][0])
        assert all(b<lo or (a,b,h)==(lo,hi,f) for (a,b),h in intervals)
        if f.degree()!=3:
            continue
        comb=sum((2**i*m for i,m in enumerate(matrices)),sp.zeros(6))
        factors=comb.charpoly(x).as_poly().factor_list()[1]
        assert all(n==1 for h,n in factors)
        actual[r['id']]=(tuple(sorted(h.degree() for h,n in factors)),
                         tuple(sorted(int(-h.TC()) for h,n in fs if h.degree()==1 for _ in range(n))))
    assert actual=={
        'R6_1_23':((3,3),()),'R6_2_124':((3,3),(9,9,9)),
        'R6_2_140':((1,1,1,3),(9,9,9)),'R6_7_2274':((1,1,1,3),(5,5,5))}


if __name__=='__main__':
    bootstrap()
    modeled()
    print('Four exact ratio bounds and all modeled cubic character fields checked.')
