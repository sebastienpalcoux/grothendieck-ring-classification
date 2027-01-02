"""One moving pair, at most one four and no quadruple.

This uses all finite spectra. See tail.py for the unbounded branch.
"""
from collections import Counter
from math import prod

from common import Q, dot, indicators, match, triples
from division import content, exponent, tests
import q_five_frames as old
from q_five_arithmetic import finite
from q_multi import operators
from q_static import bounds, inverse_bound, mass, unit, upper_root


def cubic(rec):
    c,fs,fac,parity,starts = rec
    if fs[:4] == (4,7,7,7):
        old.seven(rec,False)
        assert fac[1][0] == 3 and c == 8
    else:
        assert c == 5 and fs == (5,7,7,7,1372)
        s = mass(fs)
        # Odd codegrees have evaluation one. Bound the last by Cauchy.
        lower = 1-Q(1,5)-Q(3,7)-upper_root(Q(7,1372))
        _, upper = bounds(c,fs,s,s,inverse_bound(c,fs,1))
        assert lower > Q(29,100) and upper < lower


def signs(c, fs, sp, fr, h, v, s, j, T, du, Z):
    B = dot(v,v)
    for nu in indicators(du,fr,sp,h,v,Z):
        q = s*dot(nu,h)
        lo, hi = bounds(c,fs,s,s,s/T,dot(nu,nu))
        if not lo <= q <= hi:
            continue
        b = dot(v,nu)
        if any((x*s+q-2*b*s/(j*B))**2*(T-2) > cap*(T+2)
               for x,cap in operators(c)):
            continue
        yield nu


def inspect(c,fs,n,j,s,h,v,fr,du,Z,valid):
    print('Terminal',c,fs,'index',n,'j',j,'admissible signs',valid)
    if c == 5:
        assert n == 6 and j == 2 and j/(s*dot(v,v)) == Q(40,81)
        if fs[0] == 4:
            # The second sign choice is also retained. The joint obstruction
            # uses the table and therefore applies to BOTH choices.
            assert set(valid) == {(1,)*7,(1,)*6+(-1,)}
            nu = (1,)*7
        else:
            nu, = valid
        assert old.twins(fs,nu,h,v,fr,du[0],Z) == 'twins'
        return 'two tables'
    if c == 12:
        assert n == 4 and j == 2 and fs == (4,8,8,8,12) and s == Q(7,24)
        assert len(fr[-1]) == 1 and all(dot(nu,fr[-1][0]) == 8 for nu in valid)
        return 'twelve'
    assert (c,fs,n,j) == (8,(4,8,8,16,16),2,1)
    print('PSU35, permutation to the catalogue',match('PSU35', Z, du[0]))
    return 'PSU35'


def verify():
    old.preliminary()
    counts, end = Counter(), Counter()
    for rec in finite():
        c, fs, fac, parity, starts = rec
        counts['spectra'] += 1
        if any(g > 2 for g,d,f in fac):
            cubic(rec)
            counts['cubic'] += 1
            continue
        sp = old.specof(fac)
        for fr in old.frames(sp):
            counts['frames'] += 1
            v0, = old.uv(fr)
            s, h0 = old.baseh(sp,fr)
            raw = old.duals(sp,fr,(v0,),h0)
            if raw is None:
                continue
            for E, V in old.orient_finite(h0,v0):
                if any(E[i]*E[l] != raw[1][i] for i,l in enumerate(raw[0])):
                    continue
                h, v = old.interp(E,h0), old.interp(E,V)
                counts['oriented'] += 1
                options = content(h,v,s)
                assert options is not None, 'Disjoint supports require a separate proof'
                if options:
                    counts['with j'] += 1
                B = dot(v,v)
                for j in options:
                    counts['trials'] += 1
                    if not tests(h,v,s,j,fs):
                        continue
                    counts['quotients'] += 1
                    T = 2+B*j*j/s
                    n = exponent(c,T,unit)
                    if not n or not any(a <= n and (n-a) % b == 0 for a,b,*_ in starts):
                        continue
                    counts['height'] += 1
                    ff = tuple(tuple(old.interp(E,r) for r in R) for R in fr)
                    du = old.duals(sp,ff,(v,),h)
                    assert du == (raw[0],(1,)*7)
                    Z = triples(sp,ff,s,h,v,j/s)
                    if Z is None:
                        continue
                    counts['tables'] += 1
                    valid = list(signs(c,fs,sp,ff,h,v,s,j,T,du,Z))
                    if valid:
                        counts['with indicators'] += 1
                        end[inspect(c,fs,n,j,s,h,v,ff,du,Z,valid)] += 1
    print('Finite last codegree',dict(counts))
    print('Survivors before categorical exclusions', dict(end))
    assert counts == {'spectra':287,'cubic':4,'frames':3093,'oriented':4764,
                      'with j':297,'trials':307,'quotients':79,'height':79,
                      'tables':9,'with indicators':4}
    assert end == {'PSU35':1,'twelve':1,'two tables':2}


if __name__ == '__main__':
    verify()
