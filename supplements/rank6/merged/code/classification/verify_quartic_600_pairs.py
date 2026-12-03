"""Character inversion for the two quartic packets with complementary field Q(sqrt(5))."""
from itertools import permutations, product
from pathlib import Path
from fractions import Fraction
from functools import cache
from math import isqrt
import json
from sympy import Matrix, eye, zeros
import verify_quartic_600 as s

@cache
def sphere(norm, size):
    if size == 0:
        return ((),) if norm == 0 else ()
    bound = isqrt(norm)
    return tuple((i,)+v for i in range(-bound,bound+1)
                 for v in sphere(norm-i*i,size-1))

def dot(v,w):
    return sum(x*y for x,y in zip(v,w))

def gram_frame(gram, flips):
    order=sorted(range(3),key=lambda i: gram[i][i])
    assigned={}
    done=[]
    def enumerate_rows(stabilizer, depth):
        if depth == 3:
            done.append((tuple(assigned[i] for i in range(3)),stabilizer))
            return
        i=order[depth]
        possible={v for v in sphere(gram[i][i],5) if min(v)>=0 and
                  all(dot(v,w)==gram[i][j] for j,w in assigned.items())}
        while possible:
            v=min(possible)
            orbit={tuple(v[k] for k in p) for p in stabilizer}
            possible-=orbit
            assigned[i]=v
            enumerate_rows([p for p in stabilizer if tuple(v[k] for k in p)==v],depth+1)
            del assigned[i]
    enumerate_rows(list(permutations(range(5))),0)
    result=[]
    for rows,stab in done:
        pairs={(a,b) for a in sphere(6,5) for b in sphere(2,5) if dot(a,b)==2
               and all((x-y)%2==0 for x,y in zip(a,b))
               and all(dot(v,a)==dot(v,b)==int(flip) for v,flip in zip(rows,flips))}
        while pairs:
            a,b=min(pairs)
            pairs-={(tuple(a[k] for k in p),tuple(b[k] for k in p)) for p in stab}
            result.append((rows,(2,)+a,(0,)+b))
    return result

def gram_entries(dimensions, reciprocals, group, flips):
    factors=[[s.sub(s.times(dimensions[k],reciprocals[h[k]]),s.val(1))
              for k in range(4)] for h in group]
    matrix=[]
    for i in range(3):
        row=[]
        for j in range(3):
            entry=s.val(s.complement(10,20,2) if flips[i] and flips[j] else 0)
            for p,x,y in zip(reciprocals,factors[i],factors[j]):
                entry=s.plus(entry,s.times(p,s.times(x,y)))
            row.append(s.integer(entry))
        matrix.append(row)
    return matrix

def det(mat):
    if len(mat)==1:
        return mat[0][0]
    total=s.val(0)
    for j,entry in enumerate(mat[0]):
        minor=[row[:j]+row[j+1:] for row in mat[1:]]
        value=s.times(entry,det(minor))
        total=s.sub(total,value) if j%2 else s.plus(total,value)
    return total

def invert(matrix, right):
    d=det(matrix)
    assert d[0]>0 or d[1]<0
    inverse=s.recip(d) if d[0]>0 else s.neg(s.recip(s.neg(d)))
    columns=[]
    for t in range(4):
        replaced=[row[:] for row in matrix]
        for i in range(4):
            replaced[i][t]=right[i]
        columns.append(s.times(det(replaced),inverse))
    return columns

def test_frame(P,group,reciprocals,flips,frame):
    rows,a,b=frame
    matrix=[[reciprocals[i] for i in h] for h in (tuple(range(4)),)+group]
    targets=[(1,0,0,0,0,0)]+[(1,)+r for r in rows]
    dimensions=[]
    for i in range(6):
        rhs=[s.val(t[i]-Fraction(a[i]+(b[i] if flip else -b[i]),4))
             for t,flip in zip(targets,(False,)+flips)]
        dimensions.append(invert(matrix,rhs))
    # Check all triples even when the putative Perron vector is not positive.
    positive=all(v[-1][1]>=s.T for v in dimensions)
    coeff=[]
    for i,j,k in product(range(6),repeat=3):
        A,B=1,0
        for index in (i,j,k):
            A,B=A*a[index]+5*B*b[index],A*b[index]+B*a[index]
        val=s.val(Fraction(A-B,16))
        for h,p in enumerate(reciprocals):
            z=s.times(dimensions[i][h],s.times(dimensions[j][h],dimensions[k][h]))
            val=s.plus(val,s.times(z,p))
        coeff.append(s.integer(val))
    if any(c is None for c in coeff):
        return 'nonintegral'
    if not positive:
        assert any(v[-1][1]<0 for v in dimensions)
        return 'negative dimension'
    if min(coeff)<0:
        return 'negative multiplicity'
    return max(coeff)

def check_census(P):
    data=json.loads((Path(__file__).resolve().parents[1]/'rank6_atlas_crosswalk.json').read_text())
    entries=data['modeled']+data['unresolved']
    assert len(entries)==59
    for ring in entries:
        casimir=sum((Matrix(m)*Matrix(m).T for m in ring['N']),zeros(6))
        test=eye(6)
        for coefficient in [-P[0],P[1],-P[2],P[3]]:
            test=test*casimir+coefficient*eye(6)
        assert test.det()!=0

def check():
    for alpha,P,gi,flips,counts in [
        ((270,2610,8100),(540,10440,64800,129600),0,(True,True,False),2),
        ((280,2600,8000),(560,10400,64000,128000),3,(True,False,True),4)]:
        group=s.groups[gi]
        dims=[s.times(r,s.val(Fraction(P[0],alpha[0]))) for r in s.root_interval(alpha)]
        rec=[s.recip(r) for r in dims]
        gram=gram_entries(dims,rec,group,flips)
        frames=gram_frame(gram,flips)
        assert len(frames)==counts
        outcomes=[test_frame(P,group,rec,flips,frame) for frame in frames]
        print(P[0],gram,outcomes)
        if P[0]==540:
            assert sorted(map(str,outcomes))==['6','negative dimension']
            check_census(P)
        else:
            assert outcomes==['nonintegral']*4

if __name__=='__main__':
    check()
