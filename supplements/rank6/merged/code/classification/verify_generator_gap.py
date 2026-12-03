"""Exact graph bounds for simple tensor generators of rank six with dimension <= 6."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from pathlib import Path
import json

import sympy as sp

x = sp.Symbol("x")
WINDOW = 10**6

def determinant(rows):
    if not rows:
        return 1
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**j * entry * determinant(tuple(row[:j] + row[j+1:] for row in rows[1:]))
               for j, entry in enumerate(rows[0]) if entry)
determinant = lru_cache(maxsize=50000)(determinant)

def minor(M, i, j):
    return tuple(row[:j] + row[j+1:] for k, row in enumerate(M) if k != i)

def principal(M,n):
    return determinant(tuple(row[:n] for row in M[:n]))

def side_graphs():
    stats = Counter()
    for loops in product(range(6), repeat=3):
        p = [1,6]
        for a in loops:
            p.append((6-a)*p[-1] - p[-2])
        if min(p) <= 0:
            continue
        for j in (1,2,3):
            extra = 6**(2*(j+1)) if j < 3 else 0
            if sum(v*v for v in p) + extra <= WINDOW:
                continue
            for a4, a5, b, c in product(range(6), range(6), range(1,6), range(6)):
                A = [[0]*6 for _ in range(6)]
                for i,a in enumerate((0,*loops,a4,a5)):
                    A[i][i]=a
                for i in range(4):
                    A[i][i+1]=A[i+1][i]=1
                A[j][5]=A[5][j]=b
                A[j+1][5]=A[5][j+1]=c
                stats["initial"] += 1
                def shifted(k,h):
                    return tuple(tuple((k if i==m else 0) - h*A[i][m] for m in range(6)) for i in range(6))
                M = shifted(6,1)
                if any(principal(M,n) <= 0 for n in range(1,6)) or determinant(M)<0:
                    continue
                stats["radius"] += 1
                # A rational upper endpoint via exact Sylvester tests.
                left, right, h = 0, 6*64+1, 64
                while right-left>1:
                    mid=(left+right)//2
                    trial=shifted(mid,h)
                    if all(principal(trial,n)>0 for n in range(1,7)):
                        right=mid
                    else:
                        left=mid
                M=shifted(right,h)
                bounds=[Fraction(1)]
                for i in range(1,6):
                    off_cofactor=(-1)**i*determinant(minor(M,i,0))
                    assert off_cofactor>0
                    bounds.append(Fraction(determinant(minor(M,i,i)),off_cofactor))
                if sum(v*v for v in bounds)>WINDOW:
                    stats["survives"]+=1
    assert stats=={"initial":8640,"radius":3528},stats
    print("Root eccentricity four:",dict(stats))

def path_graphs():
    stats=Counter();degrees=Counter()
    def walk(diag,off,p,den):
        i=len(diag)
        if i<6:
            for b in ((1,) if i==1 else range(1,6)):
                for a in range(6):
                    det=(6-a)*p[-1]-b*b*p[-2]
                    if det<0 or (det==0 and i<5):
                        continue
                    walk(diag+[a],off+[b],p+[det],den+[b*den[-1]])
            return
        stats["all"]+=1
        if sum(Fraction(v,w)**2 for v,w in zip(p[:-1],den))<=WINDOW:
            return
        stats["initial"]+=1
        polys=[sp.Poly(1,x),sp.Poly(x,x)]
        for j in range(1,6):
            polys.append(sp.Poly(x-diag[j],x)*polys[-1]-off[j-1]**2*polys[-2])
        box=polys[-1].intervals(eps=sp.Rational(1,10000))[-1][0]
        if sum((r.eval(box[1])/w)**2 for r,w in zip(polys[:-1],den))<=WINDOW:
            return
        stats["large"]+=1
        poly,= [f for f,m in polys[-1].factor_list()[1]
                if f.count_roots(*box) or box[0]==box[1] and f.eval(box[0])==0]
        degrees[poly.degree()]+=1
        for prime in sp.primerange(2,20):
            if poly.discriminant()%prime==0:
                continue
            lengths=[g.degree() for g,m in poly.set_modulus(prime).factor_list()[1]]
            if 1 in lengths and max(lengths)>1:
                break
        else:
            raise AssertionError(("No obstruction", diag,off))
    walk([0],[],[1,6],[1])
    assert stats=={"all":201991,"initial":5312,"large":281},stats
    assert degrees=={5:22,6:259},degrees
    print("Root eccentricity five:",dict(stats),dict(degrees))

def generates(M):
    A=M+M.T
    seen={0}
    while True:
        nxt=seen|{j for i in seen for j in range(6) if A[i,j]}
        if nxt==seen:
            return len(seen)==6
        seen=nxt

def census():
    here=Path(__file__).resolve().parent
    data=json.loads((here.parent/"rank6_atlas_crosswalk.json").read_text())
    selected={k:[] for k in (3,4,5,6)}
    primitive={k:[] for k in selected}
    near_two=[]
    above_half_e6=[]
    weak_nongenerators=set()
    weak_count=0
    nonselfdual_below=[]
    nonselfdual_through=[]
    for group in ("modeled","unresolved"):
        for row in data[group]:
            qualifying={k:False for k in selected}
            flags=[];middle=False;higher=False;small_dual=False;large_dual=False
            mats=list(map(sp.Matrix,row["N"]))
            casimir=sum((M*M.T for M in mats),sp.zeros(6))
            (glo,ghi),m=casimir.charpoly(x).as_poly().intervals(eps=sp.Rational(1,10**9))[-1]
            weak=glo==ghi and glo.is_integer
            if weak:weak_count+=1
            for i,M in enumerate(mats):
                poly=(M+M.T).charpoly(x).as_poly()
                (lo,hi),m=poly.intervals(eps=sp.Rational(1,10**9))[-1]
                gen=generates(M)
                if i: flags.append(gen)
                nonselfdual=i>0 and M[i,0]==0
                if weak and nonselfdual and not gen:
                    assert lo==hi==2
                if nonselfdual and gen:
                    assert hi*hi<=316 or lo*lo>316
                    if hi*hi<=316:
                        large_dual=True
                    if hi<=8 or (lo>8 and (hi-8)**2<72):
                        small_dual=True
                    elif lo>8 and (lo-8)**2<=72<=(hi-8)**2:
                        assert poly.rem(sp.Poly((x-8)**2-72,x)).is_zero
                    else:
                        assert lo>8 and (lo-8)**2>72
                if weak and not gen:
                    f,=[q for q,_ in poly.factor_list()[1] if q.count_roots(lo,hi) or (lo==hi and q.eval(lo)==0)]
                    weak_nongenerators.add(tuple(map(int,f.all_coeffs())))
                if lo>2 and (lo-2)**2<=12<=(hi-2)**2:
                    assert poly.rem(sp.Poly(x*x-4*x-8,x)).is_zero
                elif lo>2 and (lo-2)**2>12 and hi<=12:
                    higher=True
                for k in selected:
                    assert hi<=2*k or lo>2*k
                    qualifying[k] |= hi<=2*k and gen
                if (lo-1)**2 <= 5 <= (hi-1)**2:
                    assert poly.rem(sp.Poly((x-1)**2-5,x)).is_zero
                else:
                    assert hi<4 or lo>=4
                    middle |= lo>1 and (lo-1)**2>5 and hi<4
            if middle:near_two.append(row["id"])
            if higher:above_half_e6.append(row["id"])
            if small_dual:nonselfdual_below.append(row["id"])
            if large_dual:nonselfdual_through.append(row["id"])
            for k in qualifying:
                if qualifying[k]:
                    selected[k].append(row["id"])
                    if all(flags):primitive[k].append(row["id"])
    for k,ids in selected.items():
        if k in (4,5,6):
            assert len(ids)=={4:39,5:45,6:50}[k]
        assert len(primitive[k])=={3:4,4:7,5:9,6:9}[k]
        print("Generator cutoff",k,"IDs:",", ".join(ids))
        print("No proper nontrivial fusion subcategory:",", ".join(primitive[k]))
    assert weak_count==21 and weak_nongenerators=={(1,-2),(1,0,-8),(1,-4)}
    expected_duals={f"R6_{k}_{j}" for k,js in ((1,[1,6,9,10,11]),(2,[14,34,36,40,49]),(3,[47]),(4,[22,91])) for j in js}
    assert set(nonselfdual_below)==expected_duals
    assert set(nonselfdual_through)==expected_duals|{"R6_4_155"}
    print("Non-self-dual generators strictly below 4+3 sqrt(2):",", ".join(nonselfdual_below))
    assert len(above_half_e6)==33
    print("Dimension strictly above 1+sqrt(3) and at most six:",", ".join(above_half_e6))
    assert Counter(int(s.split("_")[1]) for s in selected[6])=={1:17,2:22,3:3,4:4,5:1,6:2,7:1}
    assert set(near_two)=={"R6_1_23","R6_1_34","R6_1_38","R6_2_14","R6_2_75","R6_2_128"}
    print("Objects with dimension strictly between the golden ratio and two:",", ".join(near_two))

if __name__=="__main__":
    side_graphs()
    path_graphs()
    census()
