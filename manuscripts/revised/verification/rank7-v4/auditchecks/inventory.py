"""Independent, field-first reconstruction of the catalogue assertions.
Reads the JSON tensors and stored claims, and compares after each computation.
Uses no functions from the proof package.
"""
import csv, json,sys,re
from pathlib import Path
from collections import Counter,defaultdict
from itertools import product,permutations
from math import prod,comb
from fractions import Fraction as F
from number import dimensions,character_check,char,irr,pprod
if not __debug__:raise RuntimeError('Assertions required')
BASE=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent
I=range(7)
AX=list(product(I,repeat=2))
FIX=[(0,)+p for p in permutations(range(1,7))]
E=[[int(i==j) for j in I] for i in I]
catalogue=json.loads((BASE/'baseline'/'realized_rings.json').read_text())['rings']
def mult(A,B):return [[sum(a*b for a,b in zip(u,v)) for v in zip(*B)] for u in A]
def left(N,x):return [[sum(x[k]*N[k][i][j] for k in I) for j in I] for i in I]
def tr(M):return sum(M[i][i] for i in I)
def graph(M):return min(tuple(M[p[j]][p[k]] for j,k in AX) for p in FIX)
def rows_to_set(C):return {frozenset(s) for s in C}
def clusters(rows,f):
    d=defaultdict(list)
    for r in rows:d[f(r)].append(r)
    return list(d.values())
def powers(N,x):
    B=E
    while True:
        yield B
        B=mult(B,x)

def formal(A,N,star):
    Z=left(N,[sum(N[j][star[j]][i] for j in I) for i in I])
    W=left(N,[sum(N[j][j][i] for j in I) for i in I])
    # The n*f action on a simple n-block has multiplicity n^2 in the regular action.
    # On these 33 tensors all self-dual blocks have positive sign; tested here.
    z,w=[],[]
    for r in A['formal_codegrees']:
        n=r['n']
        p=tuple(r['minpoly'])
        irr(p)
        z.extend([tuple(x*n**i for i,x in enumerate(p))]*(r['copies']*n*n))
        w.extend([p]*(r['self_dual']*n*n))
        w.extend([(1,0)]*((len(p)-1)*(r['copies']-r['self_dual'])*n*n))
    assert char(Z)==pprod(z) and char(W)==pprod(w)
    if A['number'] in [14,20,33]:
        # commutators span dimension 3 precisely for M_2 plus 3 scalars.
        V={}
        for i,j in AX:
            v=[a-b for a,b in zip(N[i][j],N[j][i])]
            for k,u in sorted(V.items()):
                if v[k]:v=[x-v[k]*y for x,y in zip(v,u)]
            if any(v):
                h=next(i for i in I if v[i])
                V[h]=[F(x,v[h]) for x in v]
        assert len(V)==3
        t,=[r for r in A['formal_codegrees'] if r['n']==2]
        f=-t['minpoly'][1]
        for v in V.values():
            assert mult([v],Z)[0]==[2*f*x for x in v]
            assert mult([v],W)[0]==[f*x for x in v]
    return W

def scope(N,star,A):
    U=frozenset(I)
    supp=[[{k for k,x in enumerate(N[i][j]) if x} for j in I] for i in I]
    allsets=[]
    for m in range(1,128,2):
        B=frozenset(i for i in I if m>>i&1)
        if all(star[i] in B and all(supp[i][j]<=B for j in B) for i in B):allsets.append(B)
    assert set(allsets)==rows_to_set(A['fusion_subrings'])
    def closure(S):return frozenset.intersection(*(B for B in allsets if B>=S))
    loc=[closure(supp[i][star[i]]) for i in I]
    ad=closure(frozenset.union(*loc))
    components={frozenset().union(*(supp[k][i] for k in ad)) for i in I}
    assert ad==frozenset(A['adjoint_subring']) and components==rows_to_set(A['grading_components'])
    assert sum(map(len,components))==7
    comps=[next(S for S in components if i in S) for i in I]
    assert all(len({comps[k] for i in C for j in D for k in supp[i][j]})==1
               for C,D in product(components,repeat=2))
    bad=frozenset.union(*(B for B in allsets if B!=U))
    assert bad in allsets and bad!=U
    gens=sorted(U-bad)
    assert gens==sorted(A['simple_generators'])
    # Derive generators another way by forward support iteration, without dual closure.
    assert gens==[i for i in I if all(mult_threshold(N,i))]
    return loc,ad,comps,len(components),allsets,gens

def mult_threshold(N,i):
    a,b={0},{0}
    while True:
        t={k for j in a for k in I if N[i][j][k]}
        if t<=b:return [k in b for k in I]
        a,b=t,b|t

def qstr(x):return ','.join(map(str,x))
def intervals(terms):
    u=max(v[0] for v in terms.values())
    win=[x for x,v in terms.items() if v[1]>=u]
    assert len(win)==1,(win,u)
    return win[0]

def graphinfo(A,N,star,gens,G,comps):
    aut=[p for p in FIX if all(star[p[j]]==p[star[j]] for j in I) and
         all(N[p[i]][p[j]][p[k]]==p0 for i,j in AX for k,p0 in enumerate(N[i][j]))]
    assert set(aut)==set(map(tuple,A['based_automorphisms']))
    orbs={tuple(sorted({p[i] for p in aut})) for i in gens}
    assert orbs=={tuple(sorted(o['labels'])) for o in A['generator_orbits']}
    n=A['number']
    for orbit in sorted(orbs):
        i=orbit[0]
        o,=[o for o in A['generator_orbits'] if i in o['labels']]
        M=N[i]
        accum=[]
        c=[]
        for j,B in zip(range(15),powers(N,M)):
            c.append(tr(B))
            accum.append(B[0][0])
            if j==0:threshold=None
            supp={k for k,x in enumerate(B[0]) if x}
            hit=supp==comps[min(supp)]
            assert supp<=comps[min(supp)]
            if threshold is None and hit:threshold=j
            if threshold is not None:assert hit
        assert threshold==o['support_threshold'] and threshold!=None
        y=sum(x*comb(4,j) for j,x in enumerate(c[:5]))
        u=(n,i)
        key=(c[1],c[2],c[4])
        assert o['trace_I_plus_M_4']==y and o['traces_1_2_4']==list(key)
        assert o['unit_14']==accum[14]
        yield dict(u=u,n=n,h=y,c=tuple(c),t=key,b=tuple(accum),a=sum(star[j]==j for j in I),
                   graph=graph(M),deg=G,sd=i==star[i],threshold=threshold)

def manuscript(table,Dbounds):
    # The ZIP includes the two exact TeX excerpts. Compare the full
    # manuscript too when running in the repository or with a supplied copy.
    text=(BASE/'inputs'/'printed-tables.tex').read_text()
    fragments=text.rstrip().split('\n% --- Moments ---\n')
    assert len(fragments)==2
    for paper in (BASE/'rank7-v4.tex', BASE.parent.parent/'rank7-v4.tex'):
        if paper.is_file():
            full=paper.read_text()
            assert all(full.count(f)==1 for f in fragments), paper
            print('Both table excerpts match',paper.name)
            text=full
    # Read the TeX itself. IDs, entries in the dimension column, and all printed moments.
    rows=[l for l in text.splitlines() if '% @ring ' in l]
    assert len(rows)==33
    for i,(A,row) in enumerate(zip(catalogue,rows,strict=True),1):
        a,b,c,_,_=row.split('&')
        assert i==int(a) and int(b)==A['multiplicity'] and A['id']==row.split()[-1]
        c=c.strip(' $')
        R,d=dimensions(i)
        D=R.add(*(R.mul(x,x) for x in d))
        if c.startswith('L'):
            assert c=={12:'L_{14}',13:'L_{15}',23:'L_{22}/2'}[i]
            assert R.mul(D,R.point(2,-1))==R.const({12:14,13:15,23:11}[i])
        elif '+' in c:
            a,b,g=map(int,re.findall(r'[0-9]+',c))
            if i in (8,9):assert (a,b,g)==(16,8,2) and D==R.point(0,0,8)
            else:assert R.f==(1,0,-g) and D==(a,b)
        else:assert D==R.const(int(c))
        if i>1 and A['multiplicity']==catalogue[i-2]['multiplicity']:
            assert Dbounds[i-1]==Dbounds[i] or Dbounds[i-1][1]<Dbounds[i][0]
    m=[]
    for l in text.split('The results, in three blocks of eleven rows')[1].split(r'\bottomrule')[0].splitlines():
        if not l or not l[0].isdigit():continue
        a=list(map(int,re.findall(r'[0-9]+',l)))
        assert len(a)==12
        for i in (0,4,8):m.append((a[i],tuple(a[i+1:i+4])))
    assert len(m)==33 and dict(m)==table
    assert {a for a,b in Counter(t[1] for t in table.values()).items() if b>1}=={55,85}
    assert {i:abs(catalogue[i-1]['global_FPdim_minpoly'][-1]) for i in [13,23]}=={13:50625,23:161051}
    for n,(c,code) in {8:(8,[4,8,8]),9:(8,[4,8,8]),30:(5,[4,5,20]),
            21:(8,[4,8,8,16,16]),29:(60,[6]*5),31:(8,[4]+[7]*4),32:(12,[4,4,6,6,12])}.items():
        A=catalogue[n-1]
        assert sorted(-t['minpoly'][1] for t in A['formal_codegrees'] if len(t['minpoly'])==2
                      for _ in range(t['copies']))==code
        _,b,h=A['global_FPdim_minpoly']
        from math import isqrt
        assert c*isqrt((b*b-4*h)//c)**2==b*b-4*h
    print('All printed catalogue dimensions, identifiers and multiplicities plus 99 moments checked')
def run():
    tab=list(csv.DictReader((BASE/'records'/'quotients.tsv').open(),delimiter='\t'))
    assert len(tab)==231 and len(catalogue)==33
    sq=[]
    ranks=Counter()
    table={}
    ties=defaultdict(list)
    graphs=[]
    sd,simple,perfect,graded,odd,fail,modular=[],[],[],[],[],[],[]
    Dmax,dmax,genmax={},{},{}
    nproper=nsmaller=allgen=0
    for n,A in enumerate(catalogue,1):
        assert n==A['number']
        N=A['N']
        assert len(N)==7 and N[0]==E and [B[0] for B in N]==E
        star=[]
        for i in I:
            assert all(len(row)==7 and all(type(x) is int and x>=0 for x in row) for row in N[i])
            q=[v[0] for v in N[i]]
            assert sum(q)==1
            star.append(q.index(1))
        assert star==A['duality']
        assert all(star[star[i]]==i and [list(v) for v in zip(*N[i])]==N[star[i]] for i in I)
        assert all(N[star[j]][star[i]][star[k]]==N[i][j][k] for i,j in AX for k in I)
        for i,j in AX:assert mult(N[j],N[i])==left(N,N[i][j])
        C=all(N[i][j]==N[j][i] for i,j in AX)
        assert C==A['commutative']==(n not in (14,20,33))
        mu=max(max(N[i][j]) for i,j in AX)
        assert mu==A['multiplicity']
        W=formal(A,N,star)
        mom=tuple(next(B[0][0] for k,B in enumerate(powers(N,W)) if k==h) for h in (1,2,3))
        assert W[0]==A['square_sum'] and list(mom)==A['unit_moments']
        assert mom[0]==sum(star[i]==i for i in I)
        table[n]=mom
        loc,ad,comps,G,Bs,gens=scope(N,star,A)
        allgen+=len(gens)
        if len(Bs)==2:simple.append(n)
        if G>1:graded.append(n)
        inv={i for i in I if N[i][star[i]]==E[0]}
        if len(inv)==1:perfect.append(n)
        R,d=dimensions(n)
        D=character_check(R,N,d)
        f=R.minimal(D)
        assert min(R.interval(v)[0] for v in d)>0
        assert f==tuple(A['global_FPdim_minpoly'])
        if f[-1]%2:odd.append(n)
        if n in (12,13,23):assert R.mul(D,R.point(2,-1))==R.const({12:14,13:15,23:11}[n])
        assert all(R.minimal(x)==tuple(p) for x,p in zip(d,A['simple_FPdim_minpolys'],strict=True))
        Dmax[n]=R.interval(D)
        dmax[n]=tuple(map(max,zip(*map(R.interval,d))))
        ties[f].append((n,mom[0],sum(i==star[i] for i in inv)))
        ranks[(C,len(f)-1)]+=1
        def mass(S):return R.add(*(R.mul(d[i],d[i]) for i in S))
        assert all(R.scale(mass(S),G)==D for S in comps)
        for i in I:
            r=tab[(n-1)*7+i]
            assert (r['row'],r['label'],r['id'])==(str(n),str(i),A['id'])
            assert r['support_closure']==qstr(sorted(loc[i])) and r['grade_order']==str(G)
            assert r['simple_minpoly']==qstr(R.minimal(d[i]))
            u=R.inv(d[i])
            for a,t in zip(('local','adjoint','global'),(mass(loc[i]),mass(ad),D)):
                y=R.mul(t,u)
                assert R.integral(y)
                q=char(R.matrix(y))
                assert r[a+'_quotient_charpoly']==qstr(q)
            ok=R.integral(R.mul(D,u,u))
            assert r['D_over_square_integral']==str(int(ok))
            if not ok:sq.append((n,i))
            nproper+=len(loc[i])<7
            nsmaller+=loc[i]<ad
        free=[i for i in gens if max(map(max,N[i]))==1]
        assert free==sorted(A['multiplicity_free_generators'])
        for i in free:genmax[(n,i)]=R.interval(d[i])
        for g in inv:
            x=0
            for k in range(1,8):
                x=N[g][x].index(1)
                if not x:break
            else:raise ArithmeticError
            if R.n==1 and any(N[g][i][i] and not R.integral(R.scale(d[i],F(1,k))) for i in I):
                fail.append(n)
        if C and len(inv)==G:
            code=pprod([tuple(r['minpoly']) for r in A['formal_codegrees'] for _ in range(r['copies'])])
            # Compare the two multisets by grouping orbit-invariant multiplicities.
            fs=Counter(R.minimal(R.mul(D,R.inv(t),R.inv(t))) for t in d)
            if all(v%(len(p)-1)==0 for p,v in fs.items()):
                if code==pprod([p for p,v in fs.items() for _ in range(v//(len(p)-1))]):modular.append(n)
        graphs.extend(graphinfo(A,N,star,gens,G,comps))
    assert ranks=={(True,1):20,(False,1):2,(True,2):7,(False,2):1,(True,3):1,(True,4):1,(True,5):1}
    assert Counter(A['multiplicity'] for A in catalogue)=={1:13,2:10,3:2,4:2,5:1,6:1,10:2,12:1,19:1}
    assert sum(R[0]==R[1] and all(len(p)==2 for p in a['simple_FPdim_minpolys'])
               for R,a in zip(Dmax.values(),catalogue))==17
    assert intervals(Dmax)==31 and intervals(dmax)==33
    comm=lambda n:catalogue[n-1]['commutative']
    assert intervals({n:v for n,v in dmax.items() if comm(n)})==31
    assert max((a['multiplicity'],a['number']) for a in catalogue if a['commutative'])==(12,32)
    assert odd==[1,13,18,23,24]
    assert simple==[1,13,21,23,25,30,31,33] and perfect==simple[1:]
    assert graded==[1,2,3,4,5,6,8,9,10,11,14,15,16,17]
    assert (len(sq),nproper,nsmaller)==(41,157,111)
    assert len(set(t[:2] for t in table.values()))==len(set(t[2] for t in table.values()))==33
    assert min(a for a in range(10) if len({a*x+y for x,y,z in table.values()})==33)==7
    assert [t for t in ties.values() if len(t)>1]==[
       [(3,7,4),(4,5,4),(5,5,2),(6,3,2)],[(8,7,2),(9,5,2)],[(10,7,2),(11,5,2)],
       [(14,5,1),(15,3,1),(16,7,4),(17,5,2)],[(26,7,4),(27,5,2)],[(30,7,1),(33,5,1)]]
    assert sorted(set(fail))==[5,6,27]
    manuscript(table,Dmax)
    assert modular==[1,8,9,10,11,13,21,23]
    assert intervals({n:v for n,v in Dmax.items() if n in {a for a,b in genmax}})==23
    # The necessary polynomial test also passes row 11. Check the duality and
    # action hypotheses used in the separate monodromy obstruction.
    t=catalogue[10]
    assert t['adjoint_subring']==list(range(5))
    assert t['N'][1]==[E[t['duality'][i] if i>=2 else 1-i] for i in I]
    assert t['duality'][2:]==[2,3,4,6,5]
    print('33 tensors, all products, associativity, subrings, formal and simple polynomials, moments, maxima OK')
    print('Modular necessary tests (group order and rational polynomial)',modular)
    print('Lines violating the fiber-functor divisibility condition',sorted(set(fail)))
    print('231 positive coordinates / all quotient and support comparisons. Proper',nproper,
          'smaller than adjoint',nsmaller,'square failures',len(sq))
    assert set(n for n,i in genmax)==set(range(1,16))|{20,21,22,23}
    assert intervals(genmax)==(13,3)
    assert allgen==107 and len(graphs)==70
    for f in (lambda r:r['graph'],lambda r:r['h'],lambda r:r['t']):
        ties=clusters(graphs,f)
        assert len(ties)==64
        print('64 graph classes, ties',[[r['u'] for r in g] for g in ties if len(g)>1])
    assert len({r['a']*r['h'] for r in graphs})==70
    for f in (lambda r:(r['a'],r['c'][2],r['c'][4]),lambda r:r['a']*r['c'][6],
              lambda r:(r['a'],r['b'][14]),lambda r:(r['a'],r['b'][:14])):
        assert all(len({r['n'] for r in rs})==1 for rs in clusters(graphs,f))
    ret=clusters(graphs,lambda r:(r['a'],r['b'][:14]))
    assert [[r['u'] for r in g] for g in ret if len(g)>1]==[[(22,4),(22,5)]]
    for h in range(1,14):
        assert any(len({r['n'] for r in g})>1 for g in clusters(graphs,lambda r:(r['a'],r['b'][h])))
    keyed={r['u']:r for r in graphs}
    for u,h in [((3,4),40),((8,1),32)]:
        assert keyed[u]['a']==7 and keyed[u]['c'][1:5]==(0,12,0,h)
    for u,k in [((8,1),0),((13,6),1)]:
        assert keyed[u]['a']==7 and keyed[u]['b'][1:14]==(0,1,0,2,0,5,0,14,0,42,0,132,k)
    for u in [(8,3),(10,5)]:assert keyed[u]['a']==7 and keyed[u]['b'][13]==0
    assert keyed[13,6]['threshold']==12 and keyed[21,5]['threshold']==8
    assert (5,6) in [tuple(o['labels']) for o in catalogue[20]['generator_orbits']]
    assert keyed[8,1]['threshold']==keyed[9,1]['threshold']==5
    T={(r['deg'],r['sd']):r['threshold'] for r in sorted(graphs,key=lambda r:r['threshold'])}
    assert T=={(1,True):12,(1,False):8,(2,True):5,(2,False):5,(7,False):0}
    print('107 generators / 70 pairs / all return tests, cutoffs and thresholds OK')
    return table,modular

if __name__=='__main__':run()
