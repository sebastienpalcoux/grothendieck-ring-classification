#!/usr/bin/env python3
"""Read, compare or identify rank-seven based rings. Standard library only.

Examples
  python3 catalogue.py list
  python3 catalogue.py show 30
  python3 catalogue.py product HeckeDual 4 6
  python3 catalogue.py match table.json
  python3 catalogue.py recognize 1161216
  python3 catalogue.py recognize 7 1154
  python3 catalogue.py graph generator.json --unit 0
  python3 catalogue.py walks 16 96 --self-dual 7
  python3 catalogue.py loops 199
  python3 catalogue.py loops 1393 --weighted
  python3 catalogue.py power14 428 --self-dual 7
  python3 catalogue.py check

Input to match is a JSON array of shape 7 x 7 x 7 or a record with
such an array at key "N". We seek a unital based isomorphism carrying
each input index to a catalogue index. The unit is detected automatically.
The polynomial convention is highest degree first throughout.
"""
from argparse import ArgumentParser, RawDescriptionHelpFormatter
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import permutations, product
import json
from math import comb
from pathlib import Path
import sys


INDICES = tuple(range(7))
DB = Path(__file__).resolve().with_name("realized_rings.json")


def load():
    with DB.open(encoding="utf-8") as data:
        return json.load(data)["rings"]


def ring(rows, key):
    for item in rows:
        if str(key) == str(item["number"]) or str(key).lower() == item["id"].lower():
            return item
    raise ValueError(f"Unrecognized row {key!r}. Use a number from 1 to 33 or a catalogue ID.")


def shape(N):
    return (isinstance(N, list) and len(N) == 7 and
            all(isinstance(M, list) and len(M) == 7 and
                all(isinstance(row, list) and len(row) == 7 and
                    all(type(x) is int and x >= 0 for x in row)
                    for row in M) for M in N))


def unit_of(N):
    units = [u for u in INDICES if
             all(N[u][i][j] == N[i][u][j] == (i == j)
                 for i, j in product(INDICES, repeat=2))]
    if len(units) != 1:
        raise ValueError("The table must have a unique two-sided basis unit.")
    return units[0]


def relabel(N, p):
    """Entry i in the new labelling has index p[i] in the given table."""
    return [[[N[i][j][k] for k in p] for j in p] for i in p]


def code(N, p):
    return tuple(N[i][j][k] for i in p for j in p for k in p)


def canonical(N):
    """Independent of labels. The permutation maps canonical indices to input."""
    u = unit_of(N)
    rest = tuple(i for i in INDICES if i != u)
    return min((code(N, (u,)+tail), (u,)+tail) for tail in permutations(rest))


def identify(rows, N):
    if not shape(N):
        raise ValueError("Expected a 7 by 7 by 7 array of nonnegative integers.")
    target, p = canonical(N)
    fingerprint = Counter(target)
    for item in rows:
        M = item["N"]
        if Counter(code(M, INDICES)) != fingerprint:
            continue
        key, q = canonical(M)
        if key == target:
            f = [q[p.index(i)] for i in INDICES]
            if relabel(M, f) != N:
                raise ArithmeticError("Internal permutation error.")
            return item, f
    return None, None


def label(i):
    return "1" if i == 0 else f"X{i}"


def decomposition(row):
    def term(k, a):
        if k == 0:
            return str(a)
        return (str(a) + "*" if a != 1 else "") + label(k)
    return " + ".join(term(k, a) for k, a in enumerate(row) if a) or "0"


def polynomial(poly):
    terms=[]
    for j,a in enumerate(reversed(poly)):
        if not a:
            continue
        var = "" if j == 0 else "x" if j == 1 else f"x^{j}"
        coeff = "" if j and abs(a)==1 else str(abs(a))
        terms.append((" + " if a>0 else " - ") + coeff + var)
    return "".join(reversed(terms)).lstrip(" +") or "0"


def display(item):
    print(f"{item['number']:2}  {item['id']:17}  {item['global_FPdim_tex']:17}  "
          f"{item['multiplicity']:2}  {'yes' if item['commutative'] else 'no ':3}   {item['model_tex']}")


def show(item):
    display(item)
    print("Global dimension is the largest real root of", polynomial(item["global_FPdim_minpoly"]))
    print("Simple objects, duals and dimension polynomials (largest real root)")
    for i,g in enumerate(item["simple_FPdim_minpolys"]):
        print(" ",label(i).ljust(4),label(item["duality"][i]).ljust(4),polynomial(g))
    print("Sum W of the seven squares", decomposition(item["square_sum"]))
    print("Unit multiplicities in W, W^2, W^3", *item["unit_moments"])
    print("Formal codegrees (one entry per root of the given polynomial)")
    for row in item["formal_codegrees"]:
        print(f"  {polynomial(row['minpoly'])}, module dimension {row['n']}, "
              f"copies {row['copies']}, self-dual {row['self_dual']}")
    print("Adjoint subring",item["adjoint_subring"])
    print("Universal grading",item["grading_components"])
    print("Proper nontrivial subrings",[s for s in item["fusion_subrings"] if 1<len(s)<7])
    print("Based automorphisms",len(item["based_automorphisms"]))
    print("Simple tensor generators",item["simple_generators"])
    print("Multiplicity-free generators",item["multiplicity_free_generators"])
    print("Realizable with a fiber functor", "yes" if item["admits_fiber_functor"] else "no")
    e=item["symmetric_center_FPdims"]
    print("Possible symmetric center dimensions",e or "none (no braiding)")
    print("Nonunit products")
    for i in range(1,7):
        for j in range(i if item["commutative"] else 1,7):
            print(f"  X{i} X{j} = {decomposition(item['N'][i][j])}")


# Exact checks independent of the construction files.
def mm(A, B):
    columns = list(zip(*B))
    return [[sum(x*y for x,y in zip(row,col)) for col in columns] for row in A]


def charpoly(A):
    """Newton identities from traces of powers."""
    poly=[1]
    tr=[0]
    B=[[int(i==j) for j in INDICES] for i in INDICES]
    for k in range(1,8):
        B=mm(A,B)
        tr.append(sum(B[i][i] for i in INDICES))
        q,r=divmod(-sum(poly[j]*tr[k-j] for j in range(k)),k)
        assert r==0
        poly.append(q)
    return poly


def divide(poly, factor):
    """Monic polynomial division, high degree first."""
    assert factor[0] == 1
    P=list(poly)
    m=len(factor)
    for i in range(len(P)+1-m):
        for j in range(1,m):
            P[i+j] -= P[i]*factor[j]
    d=len(P)+1-m
    return P[:max(d,0)], P[max(d,0):]


@cache
def irreducible(f):
    """A prime of irreducible reduction exists for each polynomial here."""
    if f[0] != 1 or len(f)<2:
        return False
    # Degree at most five. A reducible monic polynomial has a monic
    # divisor of degree 1 or 2, at most half its own degree.
    for p in (2,3,5,7,11,13):
        if all(any(r%p for r in divide(f, (1,)+g)[1])
               for d in range(1,(len(f)-1)//2+1)
               for g in product(range(p),repeat=d)):
            return True
    return False


def shifted(poly, a):
    """Coefficients of poly(a+x), low to high."""
    out=[0]*len(poly)
    for i,v in enumerate(reversed(poly)):
        for j in range(i+1):
            out[j]+=v*comb(i,j)*a**(i-j)
    return out


def perron(A, f):
    """Prove that the largest real eigenvalue has minimal polynomial f."""
    assert 2 <= len(f) <= 6 and irreducible(tuple(f))
    P=charpoly(A)
    assert not any(divide(P,f)[1])
    while len(P)>=len(f):
        R,rem=divide(P,f)
        if any(rem):
            break
        P=R
    # All coefficients of a monic polynomial shifted beyond its
    # largest real root are eventually positive. Bisect to a position
    # where f has negative constant term and all higher coefficients
    # nonnegative. Then f has a single root above the cut. Positivity
    # for the shifted residual excludes all larger roots from it.
    lo,hi=Fraction(0),Fraction(1+max(map(sum,A)))
    for _ in range(100):
        a=(lo+hi)/2
        v=shifted(f,a)
        if min(v)>=0:
            hi=a
        else:
            lo=a
            if v[0]<0 and min(v[1:])>=0 and min(shifted(P,a))>=0:
                return lo
    raise ArithmeticError(f"No separation certificate for {f}")


def closure(N, dual, members):
    seen=set(members)|{0}
    while True:
        updated=seen | {dual[i] for i in seen} | {
            k for i,j in product(seen,repeat=2) for k in INDICES if N[i][j][k]}
        if updated==seen:
            return tuple(sorted(seen))
        seen=updated


def subrings(N, dual):
    found=set()
    queue=[(0,)]
    while queue:
        s=queue.pop()
        if s in found:
            continue
        found.add(s)
        for i in INDICES:
            if i not in s:
                queue.append(closure(N,dual,(*s,i)))
    return found


def square_check(item, casimir):
    """Count coefficients directly, then check the two central spectra."""
    N = item["N"]
    w = [sum(N[i][i][j] for i in INDICES) for j in INDICES]
    assert w == item["square_sum"]
    assert w == [w[i] for i in item["duality"]]
    u = [sum(w[i]*w[j]*N[i][j][k] for i,j in product(INDICES,repeat=2))
         for k in INDICES]
    moments = [w[0], sum(a*a for a in w), sum(a*b for a,b in zip(w,u))]
    assert moments == item["unit_moments"] and u[0] == moments[1]
    W = [[sum(w[i]*N[i][j][k] for i in INDICES)
          for k in INDICES] for j in INDICES]
    h, c = charpoly(W), charpoly(casimir)
    for A in N:
        assert mm(W,A)==mm(A,W) and mm(casimir,A)==mm(A,casimir)

    def exhaust(P,f,e):
        for _ in range(e):
            assert len(P)>=len(f)
            P,rem=divide(P,f)
            assert not any(rem)
        return P

    total = Fraction(0)
    matrix_blocks = 0
    # The characteristic polynomial of multiplication by the Casimir
    # has the factor for n*f repeated n^2 times per module. The square
    # sum W acts by f on symmetric modules and zero on nonselfdual ones.
    seen=set()
    theory=[0,0,0]
    for row in item["formal_codegrees"]:
        f,n = tuple(row["minpoly"]),row["n"]
        copies,s = row["copies"],row["self_dual"]
        degree=len(f)-1
        assert 1<=degree<=5 and irreducible(f)
        assert (n,f) not in seen
        seen.add((n,f))
        assert n in (1,2) and copies>0 and 0<=s<=copies and (copies-s)%2==0
        assert all((-1)**i * a>0 for i,a in enumerate(f))
        if n==2:
            assert s==copies==degree==1
            matrix_blocks+=1
        total += n*copies*Fraction(-f[-2],f[-1])
        trace=-f[1]
        trace2=trace**2 - (2*f[2] if degree>1 else 0)
        for i,t in enumerate([degree,trace,trace2]):
            theory[i]+=n*s*t
        c=exhaust(c,[a*n**i for i,a in enumerate(f)],n*n*copies)
        h=exhaust(h,f,n*n*s)
        h=exhaust(h,[1,0],n*n*degree*(copies-s))
    assert matrix_blocks==int(not item["commutative"])
    assert c==h==[1] and total==1 and moments==theory


def check_row(item):
    N=item["N"]
    star=item["duality"]
    assert shape(N) and unit_of(N)==0 and len(star)==7
    assert all(star[star[i]]==i for i in INDICES)
    assert all(N[i][j][0]==(star[i]==j) for i,j in product(INDICES,repeat=2))
    for i,j,k in product(INDICES,repeat=3):
        assert N[i][j][k] == N[star[i]][k][j] == N[k][star[j]][i] == N[star[j]][star[i]][star[k]]
    assert item["commutative"] == all(N[i][j]==N[j][i] for i,j in product(INDICES,repeat=2))
    assert item["multiplicity"] == max(code(N, INDICES))
    # Rows label the simple multiplied on the right. Composition
    # N_i*N_j encodes left multiplication first by i, then by j.
    for i,j in product(INDICES,repeat=2):
        assert mm(N[i],N[j]) == [
            [sum(a*N[k][l][m] for k,a in enumerate(N[j][i])) for m in INDICES]
            for l in INDICES]
    good={tuple(p) for p in item["based_automorphisms"]}
    assert good=={(0,)+t for t in permutations(INDICES[1:]) if
                  code(N,(0,)+t)==code(N,INDICES)}
    assert len(good)==len(item["based_automorphisms"])
    adj={k for i,k in product(INDICES,repeat=2) if N[i][star[i]][k]}
    assert list(closure(N,star,adj))==item["adjoint_subring"]
    expected = subrings(N,star)
    assert len(item["fusion_subrings"]) == len(expected)
    assert set(map(tuple,item["fusion_subrings"])) == expected
    generators=[i for i in INDICES if len(closure(N,star,{i}))==7]
    assert generators==item["simple_generators"] and generators
    assert item["multiplicity_free_generators"]==[i for i in generators if
                                                    all(max(row)==1 for row in N[i])]
    assert tuple(i for i in INDICES if i not in generators) in expected
    # Realizability of a given braiding is proved in the manuscript.
    # Check all center dimensions against the symmetric subring candidates.
    dims=item['simple_FPdim_minpolys']
    # Necessity by partial trace, sufficiency by construction in this rank.
    allowed=all(len(p)==2 for p in dims) and all(
        dims[x][1]%len(closure(N,star,{g}))==0
        for g in INDICES if dims[g]==[1,-1] for x in INDICES if N[g][x][x])
    assert allowed is item['admits_fiber_functor']
    centers=item['symmetric_center_FPdims']
    assert centers==sorted(set(centers)) and (not centers or item["commutative"])
    possible = {sum(dims[i][1]**2 for i in s) for s in expected
                if all(len(dims[i])==2 for i in s)}
    assert set(centers)<=possible
    comps=item["grading_components"]
    assert comps[0]==item["adjoint_subring"]
    assert sorted(i for c in comps for i in c)==list(INDICES)
    assert len(comps) in (1,2,7)
    for c in comps:
        for i in c:
            assert c==[j for j in INDICES if any(N[k][i][j] for k in comps[0])]
    casimir=[[sum(N[i][j][l]*N[i][k][l] for i,l in product(INDICES,repeat=2))
              for k in INDICES] for j in INDICES]
    square_check(item,casimir)
    perron(casimir,item["global_FPdim_minpoly"])
    for i in INDICES:
        perron(N[i],item["simple_FPdim_minpolys"][i])
    return canonical(N)[0]


def walk_counts(M):
    square=mm(M,M)
    return [sum(A[i][i] for i in INDICES) for A in (M,square,mm(square,square))]


def graph_map(M, A, root=None):
    """Find one input-to-catalogue vertex map, optionally fixing the unit."""
    for f in permutations(INDICES):
        if root is not None and f[root]!=0:
            continue
        if all(M[i][j]==A[f[i]][f[j]] for i in INDICES for j in INDICES):
            return list(f)
    return None


def generators(rows, dual=None, traces=None, unit14=None, graph=None, root=None, loops=None, weighted=False):
    if graph is not None:
        if not shape([graph]*7):
            raise ValueError("Expected a 7 by 7 matrix of nonnegative integers.")
        traces=walk_counts(graph)
    for r in rows:
        if dual is not None and r['unit_moments'][0]!=dual:
            continue
        for data in r['generator_orbits']:
            if loops is not None:
                multiplier=r['unit_moments'][0] if weighted else 1
                if multiplier*data['trace_I_plus_M_4']!=loops:
                    continue
            t=data['traces_1_2_4']
            if traces and any(i is not None and i!=j for i,j in zip(traces,t)):
                continue
            if unit14 is not None and unit14!=data["unit_14"]:
                continue
            f=None
            if graph is not None:
                A=r['N'][data['labels'][0]]
                f=graph_map(graph,A,root)
                if f is None:
                    continue
            yield r,data,f


def check_graphs(rows):
    """The adjacency matrix uses the simple being multiplied as the row."""
    triples={}
    augmented, pair_test, sixth, all_returns = {}, {}, {}, {}
    even={}
    moments={}
    fourteen={}
    polys={}
    for r in rows:
        a=r['unit_moments'][0]
        t=r['number']
        seen=set()
        for g in r['generator_orbits']:
            orbit=g["labels"]
            i=orbit[0]
            assert sorted({f[i] for f in r["based_automorphisms"]})==orbit
            assert not seen.intersection(orbit)
            seen.update(orbit)
            A=r["N"][i]
            tr=walk_counts(A)
            assert g['traces_1_2_4']==tr
            key=tuple(tr)
            triples.setdefault(key,[]).append((t,i))
            S=mm(A,A)
            C=mm(S,A)
            c3=sum(C[j][j] for j in INDICES)
            c6=sum(C[j][k]*C[k][j] for j in INDICES for k in INDICES)
            h=7+4*tr[0]+6*tr[1]+4*c3+tr[2]
            plus=[[A[u][v]+int(u==v) for v in INDICES] for u in INDICES]
            assert h==g["trace_I_plus_M_4"]==walk_counts(plus)[2]
            if (t,i) in ((3,4),(8,1)):
                assert tr==[0,12,40 if t==3 else 32] and a==7 and c3==0
                assert sum(mm(C,S)[j][j] for j in INDICES)==0
            if (t,i) in ((4,5),(5,4)):
                assert a==5 and tr[2]==40
            augmented.setdefault(h,[]).append((t,i))
            assert a*h not in pair_test
            pair_test[a*h]=(t,i)
            assert sixth.setdefault(a*c6,t)==t
            assert polys.setdefault(tuple(charpoly(A)),key)==key
            assert even.setdefault((a,*tr[1:]),t)==t
            v=[int(j==0) for j in INDICES]
            b=[]
            for _ in range(14):
                v=[sum(x*y for x,y in zip(v,col)) for col in zip(*A)]
                b.append(v[0])
            assert g["unit_14"]==b[-1]
            all_returns.setdefault((a,*b[:13]),[]).append((t,i))
            assert fourteen.setdefault((a,b[-1]),t)==t
            assert moments.setdefault((a,*b[:13]),t)==t
            # Verify the ambiguity at lengths 1 through 12.
            if (t,i) in ((8,1),(13,6)):
                assert b[:12]==[0,1,0,2,0,5,0,14,0,42,0,132] and a==7
                assert b[12:]==([0,428] if t==8 else [1,429])
            if (t,i) in ((8,3),(10,5)):
                assert a==7 and b[12]==0
        assert sorted(seen)==r['simple_generators']
    assert sum(map(len,triples.values()))==70 and len(triples)==len(polys)==64
    assert len(pair_test)==70 and len(sixth)==65
    assert sorted(augmented.values())==sorted(triples.values())
    assert [v for v in all_returns.values() if len(v)>1]==[[(22,4),(22,5)]]
    pairs=sorted(v for v in triples.values() if len(v)>1)
    assert pairs==[[(3,4),(5,4)],[(4,5),(6,5)],[(8,3),(9,3)],[(14,3),(15,3)],
                   [(16,6),(17,6)],[(26,6),(27,6)]]
    for (a,i),(b,j) in pairs:
        A=rows[a-1]['N'][i]
        B=rows[b-1]['N'][j]
        assert graph_map(A,B,0) is not None
    print("Verified 70 generator orbits, 64 graphs, all six shared graphs and the closed walk tests.")


def power_thresholds(rows):
    """Check when the tensor powers first fill their homogeneous component."""
    sizes, best, winners = Counter(), {}, {}
    for item in rows:
        comps=item['grading_components']
        for x in item['simple_generators']:
            key=(len(comps),x==item['duality'][x])
            sizes[key]+=1
            p=item['N'][x]
            support={0}
            # Every component has a different size in the order-two case.
            for k in range(14):
                if support in (set(c) for c in comps):
                    break
                support={j for i in support for j in INDICES if p[i][j]}
            else:
                raise AssertionError("No full component through the tested powers")
            record=next(g for g in item['generator_orbits'] if x in g['labels'])
            assert k==record['support_threshold']
            if k>best.get(key,-1):
                best[key]=k
                winners[key]=set()
            if k==best[key]:
                winners[key].add((item['number'],x))
    assert sizes=={(1,True):56,(1,False):18,(2,True):17,(2,False):10,(7,False):6}
    assert best=={(1,True):12,(1,False):8,(2,True):5,(2,False):5,(7,False):0}
    assert winners[1,True]=={(13,6)}
    assert winners[1,False]=={(21,5),(21,6)}
    assert winners[2,True]=={(8,1),(8,5)}
    assert winners[2,False]=={(9,1),(9,5)}
    print("Verified the sharp support thresholds of all 107 simple generators.")


def check(rows):
    if not __debug__:
        raise SystemExit("Run without -O. The checks include assertions.")
    assert len(rows)==33 and len({r["id"] for r in rows})==33
    assert [r["number"] for r in rows]==list(range(1,34))
    representatives={check_row(item) for item in rows}
    assert len(representatives)==33
    # Use just the seven squares and the global dimension as a second test.
    def squares(item):
        N=item["N"]
        a=sum(N[i][i][0] for i in INDICES)
        b=sum(N[i][i]==[1,0,0,0,0,0,0] for i in INDICES)
        return (tuple(item["global_FPdim_minpoly"]),a,b)
    assert len({squares(item) for item in rows})==33
    ties={}
    rational={}
    for r in rows:
        p,a,b=squares(r)
        ties.setdefault(p,{})[r["number"]]=(a,b)
        if len(p)==3 and r["commutative"]:
            rational[r["number"]]=sorted(-f["minpoly"][1] for f in r["formal_codegrees"]
                    if len(f["minpoly"])==2 for _ in range(f["copies"]))
    assert {tuple(g):list(g.values()) for g in ties.values() if len(g)>1}=={
        (3,4,5,6):[(7,4),(5,4),(5,2),(3,2)],(14,15,16,17):[(5,1),(3,1),(7,4),(5,2)],
        (10,11):[(7,2),(5,2)],(26,27):[(7,4),(5,2)],(8,9):[(7,2),(5,2)],(30,33):[(7,1),(5,1)]}
    assert rational=={8:[4,8,8],9:[4,8,8],30:[4,5,20],21:[4,8,8,16,16],
                      29:[6]*5,31:[4]+[7]*4,32:[4,4,6,6,12]}
    assert [abs(rows[i-1]['global_FPdim_minpoly'][-1]) for i in (13,23)]==[50625,161051]
    assert {r['number'] for r in rows if r["global_FPdim_minpoly"][-1]%2}=={1,13,18,23,24}
    print("Verified 33 distinct based rings, all dualities, subrings, adjoint subrings and automorphisms.")
    assert len({r['unit_moments'][2] for r in rows})==33
    assert len({tuple(r['unit_moments'][:2]) for r in rows})==33
    def distinct(a):
        return len({r['unit_moments'][1]+a*r['unit_moments'][0] for r in rows})==33
    assert [a for a in range(8) if distinct(a)]==[7]
    assert Counter(len(r['grading_components']) for r in rows)=={1:19,2:13,7:1}
    assert [r['number'] for r in rows if len(r['grading_components'])>1]==[
        *range(1,7),*range(8,12),*range(14,18)]
    assert [r['number'] for r in rows if r["multiplicity_free_generators"]]==[*range(1,16),20,21,22,23]
    c=[(r["number"],r["symmetric_center_FPdims"],r["global_FPdim_minpoly"]) for r in rows]
    assert sum(bool(e) for i,e,f in c)==18
    assert [i for i,e,f in c if 1 in e]==[1,8,9,10,13,21,23]
    assert [i for i,e,f in c if len(f)==2 and -f[1] in e]==[1,3,4,7,15,18,19,22,24,25,28]
    assert [i for i,e,f in c if any(d>1 and f!=[1,-d] for d in e)]==[3,4,7,12,15]
    assert sum(r['admits_fiber_functor'] for r in rows)==14
    assert [r['number'] for r in rows if not r['admits_fiber_functor'] and
            all(len(p)==2 for p in r['simple_FPdim_minpolys'])]==[5,6,27]
    print("Verified the fiber functor criterion on all 33 rings.")
    power_thresholds(rows)
    check_graphs(rows)
    print("Verified generators and consistency of the symmetric center data.")
    print("Verified all 264 dimension polynomials and their largest real roots.")
    print("Verified formal codegrees, universal gradings and recognition by tensor squares.")
    print("Degrees",dict(sorted(Counter(len(r["global_FPdim_minpoly"])-1 for r in rows).items())))
    print("Multiplicities",dict(sorted(Counter(r["multiplicity"] for r in rows).items())))


def main():
    parser=ArgumentParser(description=__doc__, formatter_class=RawDescriptionHelpFormatter)
    commands=parser.add_subparsers(dest="task")
    commands.add_parser("list",help="list all 33 entries")
    commands.add_parser("check",help="verify the exact catalogue data")
    commands.add_parser("show",help="show dimensions, subrings and products").add_argument("row")
    pair=commands.add_parser("product",help="return the ordered product Xi Xj")
    pair.add_argument("row")
    for name in ("i","j"):
        pair.add_argument(name,type=int,choices=INDICES)
    search=commands.add_parser("recognize",help="given realizability, look up a ring by unit multiplicities")
    search.add_argument("values",nargs="+",type=int,help="supply m3 alone, or m1 and m2")
    match=commands.add_parser("match",help="identify a labelled multiplication table")
    match.add_argument("table",help="path to JSON file, or - to read standard input")
    export=commands.add_parser("export",help="print one full record in JSON")
    export.add_argument("row")
    for name,helptext in (("graph","compare a generator graph as a directed matrix"),
                          ("walks","given a simple generator, identify by closed walk counts"),
                          ("loops","identify a generator by Tr((I+M)^4), optionally weighted"),
                          ("power14","given a simple generator, identify by its fourteenth power")):
        tool=commands.add_parser(name,help=helptext)
        tool.add_argument("--self-dual",type=int,choices=(1,3,5,7),help="number of self-dual simples including the unit")
        if name=="graph":
            tool.add_argument("matrix",help="path to a 7 by 7 JSON matrix, or - for standard input")
            tool.add_argument("--unit",type=int,choices=INDICES,help="optional index of the unit")
        elif name=="loops":
            tool.add_argument("value",type=int)
            tool.add_argument("--weighted",action="store_true",help="input is multiplied by the number of self-dual simples")
        elif name=="walks":
            tool.add_argument("t2",type=int)
            tool.add_argument("t4",type=int)
            tool.add_argument("--t1",type=int)
        else:
            tool.add_argument("value",type=int,help="unit multiplicity in X to power 14")
    args=parser.parse_args()
    try:
        rows=load()
        if args.task=="check":
            check(rows)
        elif args.task=="recognize":
            if len(args.values) not in (1,2):
                parser.error("Supply either m3 alone or the two values m1 m2.")
            def key(r):
                return r["unit_moments"][2:] if len(args.values)==1 else r["unit_moments"][:2]
            hits=[item for item in rows if key(item)==args.values]
            if not hits:
                print("No catalogue entry has these unit multiplicities.")
                return 1
            for item in hits:
                display(item)
        elif args.task in ("graph","walks","loops","power14"):
            if args.task=="graph":
                src=sys.stdin.read() if args.matrix=="-" else Path(args.matrix).read_text(encoding="utf-8")
                matrix=json.loads(src)
                if matrix is None:
                    parser.error("Supply a 7 by 7 JSON matrix.")
                hits=generators(rows,args.self_dual,graph=matrix,root=args.unit)
            elif args.task=="loops":
                hits=generators(rows,args.self_dual,loops=args.value,weighted=args.weighted)
            elif args.task=="walks":
                hits=generators(rows,args.self_dual,traces=[args.t1,args.t2,args.t4])
            else:
                hits=generators(rows,args.self_dual,unit14=args.value)
            found=False
            for r,data,f in hits:
                found=True
                display(r)
                print("  Generator labels",data["labels"],"  self-dual count",r["unit_moments"][0],
                      "  traces at 1, 2, 4",data["traces_1_2_4"],
                      "  Tr((I+M)^4)",data["trace_I_plus_M_4"])
                if f:
                    print("  Vertex map to the graph of",label(data["labels"][0]),f)
            if not found:
                print("No simple generator in the catalogue matches these data.")
                return 1
        elif args.task=="match":
            src=sys.stdin.read() if args.table=="-" else Path(args.table).read_text(encoding="utf-8")
            data=json.loads(src)
            item,f=identify(rows,data.get("N") if isinstance(data,dict) else data)
            if item is None:
                print("No based isomorphism to any of the 33 tables.")
                return 1
            display(item)
            print("Input indices 0 through 6 map to", f)
        elif args.task in ("product","show","export"):
            item=ring(rows,args.row)
            if args.task=="product":
                print(f"{label(args.i)} {label(args.j)} = {decomposition(item['N'][args.i][args.j])}")
            elif args.task=="export":
                print(json.dumps(item,indent=2))
            else:
                show(item)
        else:
            print("No. ID                 Global dimension   μ   Comm. Model")
            for item in rows:
                display(item)
    except (KeyError,OSError,ValueError) as exc:
        parser.error(str(exc))
    return 0


if __name__=="__main__":
    sys.exit(main())
