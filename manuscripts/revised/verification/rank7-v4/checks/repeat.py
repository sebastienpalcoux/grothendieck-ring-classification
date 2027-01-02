"""The repeated static codegree in rank seven.

At six we need the two imaginary pairs but no prior formula for the
invertibles. At seven and eight we permit all quadratic pair types.
The cyclic cubic is checked with projected rows before full reconstruction.
"""
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, product
from math import isqrt, lcm

from common import Q, dot, match, triples
from division import content, tests, exponent
from q_repeat import projected
from q_static import (starts, bounds, divisors, fundamental, inverse_bound,
                      mass, normclass, sf, unit)
from one import signs
import q_five_frames as old


def shapes(g, f):
    if g == 6:
        yield ((6,-3),(6,-3),(f,0))
        return
    assert g in (7,8)
    opts = [-7] if g == 7 else [8,-4,-8]
    size = 4 + int(g == f)
    for j in range(size//2+1):
        for ds in combinations_with_replacement(opts,j):
            rows = ((f,0),)*(g != f) + tuple((g,d) for d in ds) + ((g,0),)*(size-2*j)
            yield tuple(sorted(rows))


def arithmetic():
    for g in range(6,14):
        for f in range(4,500):
            fs = (g,)*4 + (f,)
            L = lcm(f,g)
            A = L - 4*(L//g) - L//f
            if 5*A*A > L*L + 20:
                continue
            s = Q(A,L)
            for c in range(5,217):
                if c*A*A > L*L + 4*c:
                    break
                if not fundamental(c):
                    continue
                for e in (0,1):
                    h = starts(c,fs,e)
                    if not h:
                        continue
                    m = min(t[0] for t in h)
                    a,b = bounds(c,fs,s,s,inverse_bound(c,fs,m), 3 if g==6 else 7)
                    if a>b:
                        continue
                    if (g%2 or g==6) and f!=g:
                        vals = (1,) if f%2 else range(-isqrt(7*f),isqrt(7*f)+1)
                        if not any((f+t)%2==0 and a<=1-Q(4,g)-Q(t,f)<=b for t in vals):
                            continue
                    r = sf(c*(normclass(c) if e else 1))
                    for B in divisors(L*A):
                        if B*L%A:
                            continue
                        D = B*L//A
                        if sf(D)==r and not (f*g**4)%D:
                            yield g,f,B,c,e


def high_degree(g,f,B,count):
    # A cubic at seven forces all simples self-dual.
    # Test the projection of nu-1 to the complement of the four sevens.
    assert g in (7,10)
    s = 1-Q(4,g)-Q(1,f)
    A = s*lcm(g,f)
    for u,w,t,p in projected(g,f,B):
        assert g==7
        count['seven projections'] += 1
        h = (1,)+tuple(x/A for x in p)
        v = (0,)+u
        choices = content(h,v,s)
        assert choices is not None
        for j in choices:
            if not tests(h,v,s,j,(g,f)):
                continue
            count['seven quotients'] += 1
            assert (f,B,j) == (4,35,1)
            for nu in product((-1,1), repeat=6):
                a,b = Q(dot(w,nu),f),Q(dot(u,nu),B)
                assert any(x!=a*(y-z)+r*b for x,y,z,r in zip(nu,w,h[1:],u))


def run(g,f,allowed,count):
    fs = (g,)*4+(f,)
    for sp in shapes(g,f):
        for fr in old.frames(sp):
            count['frames'] += 1
            v0, = old.uv(fr)
            s,h0 = old.baseh(sp,fr)
            raw = old.duals(sp,fr,(v0,),h0)
            if raw is None:
                continue
            for E,V in old.orient_finite(h0,v0):
                if any(E[i]*E[l]!=raw[1][i] for i,l in enumerate(raw[0])):
                    continue
                count['oriented'] += 1
                h,v = old.interp(E,h0),old.interp(E,V)
                B = dot(v,v)
                if B not in allowed:
                    continue
                count['B'] += 1
                options = content(h,v,s)
                if options is None:
                    assert g==f==6 and h.count(1)==6
                    count['near group'] += 1
                    continue
                for j in options:
                    if not tests(h,v,s,j,fs):
                        continue
                    count['quotients'] += 1
                    T = 2+B*j*j/s
                    for c,e in sorted(allowed[B]):
                        n = exponent(c,T,unit)
                        if not n or not any(a<=n and (n-a)%b==0 for a,b,*_ in starts(c,fs,e)):
                            continue
                        count['height'] += 1
                        ff = tuple(tuple(old.interp(E,r) for r in R) for R in fr)
                        du = old.duals(sp,ff,(v,),h)
                        assert du == (raw[0],(1,)*7)
                        Z = triples(sp,ff,s,h,v,j/s)
                        if not Z:
                            continue
                        count['triples'] += 1
                        assert (g,f,c,n,j)==(7,4,8,3,1)
                        assert sp==((4,0),(7,-7),(7,-7))
                        nu, = signs(c,fs,sp,ff,h,v,s,j,T,du,Z)
                        print('Row 31', match('Rank40',Z,du[0]), 'signs',nu)


def verify():
    allowed = defaultdict(lambda: defaultdict(list))
    cnt = Counter()
    for g,f,B,c,e in arithmetic():
        cnt['arithmetic'] += 1
        if g==8 and B<4:
            assert 7-B > 1/mass((g,)*4+(f,))
            continue
        allowed[g,f][B].append((c,e))
    for (g,f),lst in sorted(allowed.items()):
        if g in (7,10):
            for B in lst:
                high_degree(g,f,B,cnt)
        if g==10:
            continue
        assert g==6 or (g,f) in {(7,4),(7,8),(8,4),(8,8)}
        if g==8:
            for B in lst:
                delta = B/mass((g,)*4+(f,))
                assert g**4*f/delta < 2**11
        run(g,f,lst,cnt)
    print('Repeated codegrees',dict(cnt))
    assert cnt == {'arithmetic':43,'frames':727,'oriented':526,'B':516,
                   'near group':4,'seven projections':12,'seven quotients':1,
                   'quotients':398,'height':326,'triples':2}


if __name__ == '__main__':
    verify()
