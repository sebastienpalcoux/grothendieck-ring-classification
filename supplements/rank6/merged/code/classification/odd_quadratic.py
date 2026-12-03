"""Reproduce the odd-exponent quadratic rank-six classification over an inert dyadic prime.

The enumeration uses exact integers and rational numbers. If provided, a catalogue
in the manuscript's JSON format is additionally compared entry by entry.
"""
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement, permutations
from math import isqrt
from pathlib import Path
import json
import sys
import sympy as sp


@cache
def squarefree_part(n):
    d = 1
    for prime, exponent in sp.factorint(n).items():
        if exponent % 2:
            d *= prime
    return int(d)


def ceiling(q):
    return -(-q.numerator // q.denominator)


def packets(number_pairs):
    """A pair is (trace,norm); a rational codegree is a singleton."""
    found = set()

    def visit(pairs, integers, mass, moment, upper, conductor, chosen):
        groups = pairs + integers
        if not groups:
            if mass == 0 and moment == 0:
                found.add((conductor, tuple(sorted(chosen))))
            return
        lower = mass / groups
        if integers:
            first = max(3, ceiling(1 / upper)) | 1
            for f in range(first, int(1 / lower) + 1, 2):
                q = Fraction(1, f)
                if q <= mass and (q < mass or groups == 1):
                    visit(pairs, integers - 1, mass-q, moment, q,
                          conductor, chosen+[(f,)])
        if not pairs:
            return
        for t in range(3, int(moment / lower) + 3):
            c = squarefree_part(t*t-4)
            if c % 8 != 5 or (conductor and conductor != c):
                continue
            for trace in range(ceiling((t+2)/upper), int((t+2)/lower)+1):
                norm, rem = divmod(trace*trace, t+2)
                q = Fraction(t+2, trace)
                loss = (t-2)*q
                if rem or not norm % 2 or loss > moment:
                    continue
                if q > mass or (q == mass and groups != 1):
                    continue
                visit(pairs-1, integers, mass-q, moment-loss, q, c,
                      chosen+[(trace, norm)])

    for moment in (1,3,5):
        visit(number_pairs, 6-2*number_pairs, Fraction(1),
              Fraction(moment), Fraction(1), 0, [])
    return sorted(found)


@cache
def positive_square_tuples(r, total, floor=1):
    if r == 0:
        return ((),) if total == 0 else ()
    return tuple((v,)+tail for v in range(floor,isqrt(total//r)+1)
                 for tail in positive_square_tuples(r-1,total-v*v,v))


def dimension_lists(t, norm, c, constant_difference):
    if t%c:
        return
    discrim, rem = divmod(t*t-4*norm,c)
    delta = isqrt(discrim)
    if rem or delta*delta != discrim:
        return
    for b in positive_square_tuples(5,t//c):
        if constant_difference and any(c*v*delta!=norm for v in b):
            continue

        def fill(i, rem_square, rem_dot, values):
            if i == 5:
                if rem_square == 0 and rem_dot == 0:
                    yield tuple(values), b
                return
            first = b[i] % 2
            if i and b[i] == b[i-1]:
                first = values[-1]
            for a in range(first, min(isqrt(rem_square), rem_dot//b[i])+1,2):
                yield from fill(i+1, rem_square-a*a, rem_dot-a*b[i], values+[a])

        yield from fill(0,t-4,delta,[])


@cache
def row_vectors(a,b,total_a,total_b):
    if total_a<0 or total_b<0:
        return ()
    if not a:
        return ((),) if total_a==total_b==0 else ()
    return tuple((n,)+rest for n in range(total_b//b[0]+1)
                 for rest in row_vectors(a[1:],b[1:],
                     total_a-n*a[0],total_b-n*b[0]))


def fusion_tensors(a,b,c,spectrum):
    rows = {}
    budget = sum(p[0] for p in spectrum)-16
    for i,j in combinations_with_replacement(range(5),2):
        twice_a=a[i]*a[j]+c*b[i]*b[j]-4*(i==j)
        twice_b=a[i]*b[j]+a[j]*b[i]
        if twice_a%2 or twice_b%2:
            return
        candidates=row_vectors(a,b,twice_a//2,twice_b//2)
        if not candidates:
            return
        weights=[sum(n*n for n in row) for row in candidates]
        least=min(weights)
        multiplicity=1+(i!=j)
        budget-=multiplicity*least
        rows[i,j]=[(multiplicity*(w-least),row) for w,row in zip(weights,candidates)]
    if budget<0:
        return
    triple_coords=list(combinations_with_replacement(range(5),3))
    by_cell={cell:[tuple(sorted((*cell,k))) for k in range(5)] for cell in rows}
    tensor={}
    variable=sp.Symbol("x")
    expected=sp.prod(variable-p[0] if len(p)==1 else
                     variable**2-p[0]*variable+p[1] for p in spectrum).as_poly()

    def fill(cells, left):
        if not cells:
            if left:
                return
            mats=[sp.eye(6)]
            for i in range(5):
                mat=sp.zeros(6)
                mat[0,i+1]=mat[i+1,0]=1
                for j in range(5):
                    for k in range(5):
                        mat[j+1,k+1]=tensor[tuple(sorted((i,j,k)))]
                if any(mat*other != other*mat for other in mats):
                    return
                mats.append(mat)
            casimir=sum((mat*mat for mat in mats),sp.zeros(6))
            if casimir.charpoly(variable).as_poly()==expected:
                yield tuple(tensor[k] for k in triple_coords)
            return
        best=None
        for cell in cells:
            keys=by_cell[cell]
            choices=[(w,row) for w,row in rows[cell] if w<=left and
                     all(k not in tensor or tensor[k]==x for k,x in zip(keys,row))]
            if not choices:
                return
            if best is None or len(choices)<len(best[1]):
                best=(cell,choices,keys)
        cell,choices,keys=best
        for w,row in choices:
            fresh=[k for k in keys if k not in tensor]
            tensor.update(zip(keys,row))
            yield from fill([e for e in cells if e!=cell],left-w)
            for k in fresh:
                del tensor[k]
    yield from fill(list(rows),budget)


def larger_root_greater(x,y):
    """Compare f from a quadratic packet x with a positive integer y."""
    t,n=x
    return 2*y<t or (2*y-t)**2<t*t-4*n


def can_be_spherical_codegree(packet, entire, irrational):
    # For m=1, try E equal to D,D' or a rational formal codegree.
    if len(packet)==2:
        t,n=packet
        return all(len(p)==2 or (t%p[0]==0 and n%(p[0]**2)==0) for p in entire)
    e=packet[0]
    t,n=irrational
    return (e*t)%n==0 and (e*e)%n==0 and all(
        len(p)==2 or e%p[0]==0 for p in entire)


def main():
    tables=[]
    spectra=[packets(i) for i in (1,2,3)]
    print("Distinct spectra before the dimension test:",[len(v) for v in spectra])
    for m,part in enumerate(spectra,1):
        if m==2:
            assert not part
        for c,spectrum in part:
            pairs=[p for p in spectrum if len(p)==2]
            if m==1:
                d=pairs[0]
                if any(len(p)==1 and not larger_root_greater(d,p[0]) for p in spectrum):
                    continue
                if not any(can_be_spherical_codegree(p,spectrum,d) for p in spectrum):
                    continue
            else:
                # In the six spectra produced here the larger root ordering agrees
                # with the trace ordering. Verify this exactly using isolating intervals.
                x=sp.Symbol("x")
                def interval(p):
                    (lo,hi),_ = sp.Poly(x*x-p[0]*x+p[1],x).intervals(eps=Fraction(1,100))[-1]
                    return lo,hi
                d=max(pairs,key=lambda p:interval(p)[0])
                if pairs.count(d)>1:
                    continue
                assert all(p==d or interval(p)[1]<interval(d)[0] for p in pairs)
            for a,b in dimension_lists(*d,c,m==1):
                for tensor in fusion_tensors(a,b,c,spectrum):
                    tables.append((c,d,spectrum,tensor))
    expected_ids={21:"G2-3",29:"Izumi-C5-dual"}
    assert sorted(c for c,_,_,_ in tables)==[21,21,29]
    if len(sys.argv)>1:
        models=json.loads(Path(sys.argv[1]).read_text())['rings']
        for c,_,_,tab in tables:
            N=next(r['N'] for r in models if expected_ids[c] in r['catalogue_ids'])
            assert any(tuple(N[p[i]][p[j]][p[k]] for i,j,k in
                             combinations_with_replacement(range(5),3))==tab
                       for p in permutations(range(1,6)))
    print("Recovered labelled tensors:",[(c,p) for c,p,_,_ in tables])
    print("The associated two based rings have maximum coefficients",
          sorted({max(t[-1]) for t in tables}))


if __name__=='__main__':
    main()
