"""Build and verify the realized rings using integer and rational arithmetic."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations, product
import json
from math import isqrt
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from catalogue import charpoly, divide, mm, relabel, shape, shifted
from tables import dimensions

I=range(7)


def read_json(root,name):
    return json.loads((root/name).read_text())


def zero(n):
    return [[0]*n for _ in range(n)]


def identity(n):
    return [[int(j==k) for j in range(n)] for k in range(n)]


def transpose(M):
    return list(map(list,zip(*M)))


def combine(matrices,coefficients):
    terms=list(zip(matrices,coefficients))
    return [[sum(c*m[i][j] for m,c in terms) for j in I] for i in I]


def casimir(tensor):
    return combine([mm(M,transpose(M)) for M in tensor],[1]*7)


def duals(N):
    return [next(j for j in I if N[i][j][0]) for i in I]


def commutative(N):
    return all(N[i][j]==N[j][i] for i,j in product(I,repeat=2))


def sl2(level,labels,twist=False):
    """Truncated Clebsch--Gordan rule, including the indicated odd-product twist."""
    n=len(labels)
    tensor=[zero(n) for _ in labels]
    for i,a in enumerate(labels):
        for j,b in enumerate(labels):
            for c in range(abs(a-b),min(a+b,2*level-a-b)+1,2):
                output=level-c if twist and a%2 and b%2 else c
                tensor[i][j][labels.index(output)]=1
    return tensor


def psu3_level_five():
    """Pieri recursion for SU(3) at level five, restricted to triality zero."""
    weights=[(a,t-a) for t in range(6) for a in range(t+1)]
    n=len(weights)
    fundamental=zero(n)
    for j,(a,b) in enumerate(weights):
        for z in ((a+1,b),(a-1,b+1),(a,b-1)):
            if z in weights:
                fundamental[j][weights.index(z)]=1
    matrices={(0,0):identity(n)}
    for t in range(1,6):
        for a in range(1,t+1):
            b=t-a
            M=mm(fundamental,matrices[a-1,b])
            for k in ((a-2,b+1),(a-1,b-1)):
                if k in matrices:
                    M=[[x-y for x,y in zip(row,v)] for row,v in zip(M,matrices[k])]
            matrices[a,b]=M
        matrices[0,t]=transpose(matrices[t,0])
    J=[i for i,(a,b) in enumerate(weights) if (a-b)%3==0]
    return [[[matrices[weights[i]][j][k] for k in J] for j in J] for i in J]


def six_plus_six():
    out=[zero(7) for _ in I]
    for i,j in product(range(6),repeat=2):
        out[i][j][(i+j)%6]=1
    for i in range(6):
        out[i][6][6]=out[6][i][6]=1
    out[6][6]=[1]*6+[6]
    return out



def dihedral_extension():
    """Rep(S3 x C2) with the exterior simple of the dihedral extension theorem."""
    # First entries are trivial, sign and plane, second entries are parity.
    labels = [(0,0),(0,1),(1,1),(1,0),(2,1),(2,0)]
    out = [zero(7) for _ in I]
    for i,(a,u) in enumerate(labels):
        for j,(b,v) in enumerate(labels):
            if a==b==2:
                terms=(0,1,2)
            elif a==2 or b==2:
                terms=(2,)
            else:
                terms=((a+b)%2,)
            for x in terms:
                out[i][j][labels.index((x,(u+v)%2))]=1
        out[i][6][6]=out[6][i][6]=out[6][6][i]=1+(a==2)
    out[6][6][6]=12
    return out


def realized_tensors(root):
    from five_four_five_positive import tensor as hecke_dual
    from noncommutative import tensor as exceptional
    from small_integral import inventory_tensors
    models = inventory_tensors()
    models.update({
        'SU26': sl2(6, list(range(7))),
        'SU26t': sl2(6, list(range(7)), twist=True),
        'Ad12': sl2(12, list(range(0, 13, 2))),
        'Ad13': sl2(13, list(range(0, 14, 2))),
        'PSU35': psu3_level_five(),
        'D12loc': read_json(root, 'quintic_certificate/conductor11_ring.json')['N'],
        'C6plus6': six_plus_six(),
        'DihedralPlus12': dihedral_extension(),
        'HeckeDual': hecke_dual(),
        'Exceptional': exceptional(),
    })
    sys.path.insert(0, str(root/'star_certificate'))
    from star_rings import products
    rank40 = products()
    assert rank40[6][6][6]==10 and sum(row.count(10) for M in rank40 for row in M)==1
    models['Rank40']=rank40
    return {name:[[list(row) for row in M] for M in T] for name,T in models.items()}


def divisors(n):
    assert n
    n=abs(n)
    return sorted({d for t in range(1,isqrt(n)+1) if not n%t
                   for d in (t,-t,n//t,-n//t)})


def candidates(f):
    """A reducible monic polynomial of degree <= 7 has a monic factor
    g of degree <= 3. Its values at 0,1,-1 divide those of f.
    For a given degree d, the first d values determine g uniquely.
    """
    assert f[0]==1 and 2<=len(f)<=8
    if not f[-1]:
        yield (1,0)
        return
    at_zero=divisors(f[-1])
    for a in at_zero:
        yield (1,a)
    if len(f)<5:
        return
    at_one=divisors(sum(f))
    for b,u in product(at_zero,at_one):
        yield (1,u-b-1,b)
    if len(f)<7:
        return
    at_minus=divisors(sum(f[::2])-sum(f[1::2]))
    for c,u,v in product(at_zero,at_one,at_minus):
        if (u+v)%2==0:
            yield (1,(u+v)//2-c,(u-v)//2-1,c)


@cache
def split(f):
    if len(f)==1:
        return ()
    for g in candidates(f):
        q,r=divide(f,g)
        if not any(r):
            return (g,)+split(tuple(q))
    return (f,)


def factors(M):
    return Counter(split(tuple(charpoly(M))))


@cache
def interval(f):
    """Isolate the largest root when all roots lie in its closed disk.
    Above the Perron root every real linear or conjugate quadratic
    factor has nonnegative shifted coefficients. Below that root
    nonnegative shifted coefficients would exclude it.
    """
    if len(f)==2:
        return (-f[1],-f[1])
    lo,hi=Q(0),Q(1+max(map(abs,f[1:])))
    while hi-lo>Q(1,2**26):
        m=(lo+hi)/2
        if min(shifted(f,m))>=0:
            hi=m
        else:
            lo=m
    return lo,hi


def largest_real_factor(matrix):
    f=tuple(charpoly(matrix))
    lo,hi=interval(f)
    # Find the unique irreducible factor with a root in our interval.
    matches=[]
    for g in set(split(f)):
        a,b=shifted(g,lo),shifted(g,hi)
        if a[0]<=0<=b[0] and min(a[1:])>=0:
            matches.append(g)
        else:
            # A negative constant with all remaining coefficients
            # nonnegative gives only one root above the lower cut.
            assert min(a)>0 or (b[0]<0 and min(a[1:])>=0) or no_zero(g,lo,hi)
    g,=matches
    return list(g)


def no_zero(f,lo,hi):
    """Constant term dominates all variations on [lo,hi]."""
    a=shifted(f,lo)
    return abs(a[0])>sum(abs(x)*(hi-lo)**j for j,x in enumerate(a) if j)


def verify_tensor(tensor):
    assert shape(tensor)
    assert tensor[0]==[M[0] for M in tensor]==identity(7)
    star=duals(tensor)
    for i in I:
        assert star[star[i]]==i and sum(row[0] for row in tensor[i])==1
        assert transpose(tensor[i])==tensor[star[i]]
        for j in I:
            assert mm(tensor[j],tensor[i])==combine(tensor,tensor[i][j])
    return [(i==0,i==star[i],sum(M[j][j] for j in I),
             sum(x*x for row in M for x in row)) for i,M in enumerate(tensor)]


def compare_tensors(first,second,labels_first,labels_second):
    if sorted(labels_first)!=sorted(labels_second):
        return False
    for tail in permutations(range(1,7)):
        p=(0,*tail)
        if [labels_first[j] for j in p]==labels_second and relabel(first,p)==second:
            return True
    return False



def square_data(tensor):
    """X = sum_i i*i. Use both central spectra to get the formal codegrees.

    In the regular representation the action of the Casimir on an
    n-dimensional block has eigenvalue n*f with multiplicity n**2.
    X acts on the same block by epsilon*f, with epsilon = 0 or +/-1.
    In this list the sign of the unique matrix block when present is
    always +1. Scalar blocks have epsilon = 0 or +1.
    """
    w=[sum(tensor[i][i][k] for i in I) for k in I]
    W=combine(tensor,w)
    C=casimir(tensor)
    assert all(mm(W,M)==mm(M,W) and mm(C,M)==mm(M,C) for M in tensor)
    c,h=factors(C),factors(W)
    codes=[]
    if not commutative(tensor):

        # 7 = 4+1+1+1. The unique degree-two character is Galois-fixed,
        # so its formal codegree is integral.
        g, = (f for f in c if c[f]>=4)
        assert len(g)==2 and g[1]%2==0
        f = (1, g[1]//2)
        assert h[f]>=4
        h[f]-=4
        c[g]-=4
        codes.append(dict(n=2, minpoly=list(f), copies=1, self_dual=1))
    for f,m in sorted(c.items(),key=lambda v:(len(v[0]),v[0])):
        if m:
            assert 0<=h[f]<=m and (m-h[f])%2==0
            codes.append(dict(n=1, minpoly=list(f), copies=m, self_dual=h[f]))
            h[(1,0)]-=(len(f)-1)*(m-h[f])
            h[f]=0
    assert not any(h.values())
    return {"square_sum":w,
            "unit_moments":[U[0][0] for U in (W,mm(W,W),mm(W,mm(W,W)))],
            "formal_codegrees":codes}


def graph_data(tensor,gen,autos,grading):
    """One representative per based automorphism orbit. Large powers need big integers."""
    data=[]
    for x in gen:
        orbit=sorted({p[x] for p in autos})
        if x!=orbit[0]:
            continue
        M=tensor[x]
        square=mm(M,M)
        traces=[sum(A[i][i] for i in I) for A in (M,square,mm(square,square))]
        v=identity(7)[0]
        t=None
        for h in range(15):
            if t is None and tuple(j for j in I if v[j]) in grading:
                t=h
            if h<14:
                v=[sum(v[i]*M[i][j] for i in I) for j in I]
        assert t is not None
        c3=sum(square[i][j]*M[j][i] for i in I for j in I)
        h4=7+4*traces[0]+6*traces[1]+4*c3+traces[2]
        data.append({"labels":orbit,"traces_1_2_4":traces,"trace_I_plus_M_4":h4,
                     "unit_14":v[0],"support_threshold":t})
    return data



def structure(tensor):
    """All fusion subrings, the adjoint subset and the group of based automorphisms."""
    star = duals(tensor)
    def closed(ids):
        return all(star[i] in ids for i in ids) and all(
            k in ids for i in ids for j in ids for k in range(7) if tensor[i][j][k])
    rings = [[0]+[i for i in range(1,7) if mask & (1<<(i-1))] for mask in range(64)]
    rings = [r for r in rings if closed(r)]
    adj = [k for k in range(7) if any(tensor[i][star[i]][k] for i in range(7))]
    subring = min((r for r in rings if set(adj)<=set(r)),key=len)
    autos = []
    for tail in permutations(range(1,7)):
        p = [0,*tail]
        if relabel(tensor,p)==tensor:
            autos.append(p)
    grading = sorted({tuple(k for k in range(7) if any(tensor[i][j][k] for i in subring))
                      for j in range(7)})
    assert sorted(i for comp in grading for i in comp)==list(range(7))
    proper = sorted(set().union(*(r for r in rings if len(r)<7)))
    assert proper in rings and len(proper)<7
    gen = [i for i in range(7) if i not in proper]
    return {"fusion_subrings":rings,"adjoint_subring":subring,
            "simple_generators":gen,
            "generator_orbits":graph_data(tensor,gen,autos,grading),
            "multiplicity_free_generators":[i for i in gen if max(map(max,tensor[i]))==1],
            "grading_components":[list(comp) for comp in grading],
            "based_automorphisms":autos}


def fiber(tensor,dims):
    """Necessary cyclic divisibility. Sufficiency in rank seven uses the models."""
    if any(len(p)!=2 for p in dims):
        return False
    for g,p in enumerate(dims):
        if p!=[1,-1]:
            continue
        perm=[row.index(1) for row in tensor[g]]
        assert sorted(perm)==list(range(7))
        order,j=1,g
        while j:
            order+=1
            j=perm[j]
        if any(perm[i]==i and dims[i][1]%order for i in range(7)):
            return False
    return True


def center_dimensions(n):
    """Mathematical input from the corollary on braided realizations."""
    return {1:[1,7], 3:[2,4,8,16], 4:[4,8,16], 7:[2,22], 8:[1], 9:[1],
            10:[1], 12:[2], 13:[1], 15:[12,24], 18:[39], 19:[52], 21:[1],
            22:[120], 23:[1], 24:[55], 25:[360], 28:[42]}.get(n,[])


def catalogue(models,table):
    """Export the exact tensors and table annotations in reading order."""
    entries = []
    for line in table.read_text().splitlines():
        if '% @ring ' not in line:
            continue
        row, key = line.split('% @ring ')
        number,mu,dim,model,ref = (field.strip() for field in row.strip().removesuffix(r'\\').split('&'))
        assert int(number)==len(entries)+1
        tensor = models[key.strip()]
        poly=largest_real_factor(casimir(tensor))
        dims=[largest_real_factor(tensor[i]) for i in range(7)]
        entries.append({
            "number":len(entries)+1,
            "id":key.strip(), "multiplicity":int(mu),
            "global_FPdim_tex":dim.strip('$'),
            "global_FPdim_minpoly":poly,
            "model_tex":model,"reference_tex":ref,
            "simple_FPdim_minpolys":dims,
            "admits_fiber_functor":fiber(tensor,dims),
            **structure(tensor), **square_data(tensor),
            "symmetric_center_FPdims":center_dimensions(int(number)),
            "commutative":commutative(tensor),
            "duality":duals(tensor),
            "N": tensor
        })
    return {
        "rank":7,
        "unit":0,
        "conventions":[
            "N[i][j][k] is the multiplicity of k in the ordered product of i and j.",
            "The smallest index is zero. Duality sends i to duality[i].",
            "The global FP dimension is the largest real root of the monic polynomial with the given descending coefficient list.",
            "L_n = n/(4 sin(pi/n)^2). Model and reference fields use the TeX notation and citation keys of the manuscript.",
            "Order is maximum coefficient, then increasing global FP dimension.",
            "Each simple dimension is the largest real root of the corresponding monic polynomial. Coefficients are in descending order.",
            "A fusion subring is specified by its simple indices. Both the unit and full subrings are included.",
            "simple_generators lists labels generating the full fusion subring. multiplicity_free_generators selects those with all N[i][j][k] at most one for fixed i.",
            "generator_orbits gives labels up to based automorphisms, traces of left multiplication M to powers 1, 2 and 4, the trace of (I+M)^4, unit multiplicity at power 14, and first power filling an entire universal grading component.",
            "admits_fiber_functor records whether some realization admits a fiber functor. The sufficiency of the cyclic divisibility test in this rank follows from the explicit models.",
            "symmetric_center_FPdims lists possible FP dimensions of the transparent subcategory over all braided realizations. An empty list means no braiding exists. This field uses the proof in the manuscript.",
            "Each automorphism lists the new indices in the order of the old ones.",
            "grading_components lists the homogeneous components of the universal grading, starting with the adjoint subring.",
            "square_sum is the coefficient vector of W, the sum of all seven tensor squares.",
            "unit_moments gives the multiplicities of the unit in W, W squared and W cubed.",
            "For each root f of minpoly, the complexified ring has copies simple modules of dimension n with formal codegree f. Of these, self_dual are self-dual for the linear anti-involution induced by duality."
        ],
        "rings":entries
    }


def sharp_bounds(rings):
    def extremum(entries,field,winner,polynomial):
        vals = [(interval(tuple(p)), name, p) for name, polynomials in entries for p in polynomials]
        ((lo,hi),name,p) = max(vals)
        assert name==winner and p==polynomial, (field,name,p)
        assert all(b<lo for (a,b),n,q in vals if n!=name or q!=p)

    for comm in (False, True):
        case = [r for r in rings if not comm or r["commutative"]]
        best = "DihedralPlus12" if comm else "Exceptional"
        mu = 12 if comm else 19
        assert [(r["id"],r["multiplicity"]) for r in case if r["multiplicity"]>=mu]==[(best,mu)]
        extremum([(r["id"],[r["global_FPdim_minpoly"]]) for r in case],
                 "global","Rank40",[1,-1120,6272])
        extremum([(r["id"],r["simple_FPdim_minpolys"]) for r in case],
                 "simple","Rank40" if comm else "Exceptional",[1,-22,-7] if comm else [1,-28,16])

    selected = [r for r in rings if r["multiplicity_free_generators"]]
    assert [r["number"] for r in selected] == [*range(1,16),20,21,22,23]
    extremum([(r["id"],[r["simple_FPdim_minpolys"][i] for i in r["multiplicity_free_generators"]])
               for r in selected], "generator", "Ad13", [1,-4,-4,1,1])
    extremum([(r["id"],[r["global_FPdim_minpoly"]]) for r in selected],
             "generator global","D12loc",[1,-165,4235,-37268,131769,-161051])
    assert max(r["multiplicity"] for r in selected)==2
    assert [r["number"] for r in rings if r["admits_fiber_functor"]]==[1,3,4,7,14,15,18,19,20,22,24,25,26,28]
    braided = [r for r in rings if r["symmetric_center_FPdims"]]
    extremum([(r["id"],[r["global_FPdim_minpoly"]]) for r in braided],
             "braided","I93",[1,-360])
    assert max(r["multiplicity"] for r in braided)==5
    for extras,key,polynomial in [(True,"Ad12",[1,-84,980,-2744]),
                                   (False,"D12loc",[1,-165,4235,-37268,131769,-161051])]:
        sub = [r for r in braided if any(
            e>=1+extras and [1,-e]!=r["global_FPdim_minpoly"] for e in r["symmetric_center_FPdims"])]
        extremum([(r["id"],[r["global_FPdim_minpoly"]]) for r in sub],"center",key,polynomial)
        assert max(r["multiplicity"] for r in sub)==2
    simple = [r["number"] for r in rings if len(r["fusion_subrings"])==2]
    perfect = [r["number"] for r in rings if r["simple_FPdim_minpolys"].count([1,-1])==1]
    assert simple==[1,13,21,23,25,30,31,33] and perfect==simple[1:]
    grading = Counter()
    for r in rings:
        N, sub = r["N"],r["adjoint_subring"]
        components = {tuple(k for k in range(7) if any(N[i][j][k] for i in sub)) for j in range(7)}
        assert sorted(k for w in components for k in w)==list(range(7))
        grading[len(components)] += 1
    assert grading=={1:19,2:13,7:1}
    assert [r["number"] for r in rings if not r["commutative"]]==[14,20,33]
    print("Sharp dimensions, simple subrings, and universal gradings verified.")


def verify(root, table):
    groups = defaultdict(list)
    models = realized_tensors(root)
    inventory = catalogue(models,table)
    assert inventory == read_json(root,'realized_rings.json')
    assert [x['multiplicity'] for x in inventory['rings']] == [1]*13+[2]*10+[3]*2+[4]*2+[5,6,10,10,12,19]
    assert Counter(len(x["global_FPdim_minpoly"])-1 for x in inventory["rings"])=={1:22,2:8,3:1,4:1,5:1}
    assert sum(all(len(p)==2 for p in x["simple_FPdim_minpolys"]) for x in inventory["rings"])==17
    assert sum(not x['commutative'] for x in inventory['rings']) == 3
    # The recognition table is printed in three horizontal blocks.
    seen = set()
    for line in (root/"recognition.tex").read_text().splitlines():
        if line and line[0].isdigit() and line.count('&')==11:
            data = list(map(int,line.strip().removesuffix(r'\\').split('&')))
            for i in (0,4,8):
                no = data[i]
                assert no not in seen
                seen.add(no)
                assert inventory["rings"][no-1]["unit_moments"] == data[i+1:i+4]
    assert seen == set(range(1,34))
    sharp_bounds(inventory["rings"])
    names = []
    counts = Counter()
    previous = None
    for row in inventory['rings']:
        name,mu=row['id'],row['multiplicity']
        names.append(name)
        tensor=models[name]
        assert max(max(map(max,m)) for m in tensor)==mu,name
        fingerprint=verify_tensor(tensor)
        p=tuple(row["global_FPdim_minpoly"])
        # The Perron character is strictly positive and diagonalizes
        # the Casimir with eigenvalue D. Check the printed radical or
        # trigonometric formula by exact multiplication in its field.
        dimensions(row)
        lo,hi=interval(p)
        if previous:
            prev_mu,prev_hi,prev_poly=previous
            assert prev_mu<mu or (prev_mu==mu and (prev_poly==p or prev_hi<lo)),name
        previous=mu,hi,p
        groups[p].append((name,tensor,fingerprint))
        counts[mu]+=1

    assert len(names) == len(set(names)) == len(models) and set(names) == set(models)
    for entries in groups.values():
        for a, b in combinations(entries, 2):
            assert not compare_tensors(a[1], b[1], a[2], b[2]), (a[0], b[0])
    print(f"{len(names)} pairwise nonisomorphic realized tensors. "
          f"Exact global dimensions and ordering verified. Multiplicity counts: {dict(counts)}")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run without -O. The checks include assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument('--table', type=Path)
    parser.add_argument('--export', action='store_true', help='rebuild the JSON catalogue on stdout')
    options = parser.parse_args()
    table = options.table or options.root/'realized_inventory.tex'
    if options.export:
        print(json.dumps(catalogue(realized_tensors(options.root),table),indent=2))
    else:
        verify(options.root,table)
