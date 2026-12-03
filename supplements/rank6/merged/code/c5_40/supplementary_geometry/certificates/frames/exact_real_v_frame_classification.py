"""Exact certificate for the elementary real and complex EITFF(8,6,3) classification.

The proof reduces every frame to two tetrahedron chiralities and one
edge sign.  This checks the finite normal forms over Q(sqrt(5)), excludes
the wrong sign, and matches the inherited canonical five-projector traces.
No numerical eigenvectors, ranks, or tolerances occur.
"""
from pathlib import Path
import json
import sympy as sp
import exact_real_six_three_planes as canonical

r=sp.sqrt(5)
I=sp.eye(3)
Q=sp.Rational


def cross(v):
    x,y,z=v
    return sp.Matrix([[0,-z,y],[z,0,-x],[-y,x,0]])


def clean(A):
    return A.applyfunc(sp.expand)


signs=[sp.Matrix(v) for v in
       ((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))]
assert all(v.dot(v)==3 for v in signs)
assert all(signs[i].dot(signs[j])==-1 for i in range(4) for j in range(i))


def normal_form(chirality,epsilon):
    ss=[sp.diag(chirality,1,1)*v for v in signs]
    R={(i,i):I for i in range(6)}
    for i in range(1,6):
        R[0,i]=R[i,0]=I
    for j,v in enumerate(ss,2):
        R[1,j]=clean(-Q(11,16)*I+Q(9,16)*v*v.T+Q(3,16)*r*cross(v))
        R[j,1]=R[1,j].T
    for i in range(2,6):
        for j in range(i+1,6):
            t=ss[i-2]-ss[j-2]+epsilon*r*ss[i-2].cross(ss[j-2])
            R[i,j]=clean(-Q(11,16)*I+Q(9,256)*t*t.T+Q(3,64)*r*cross(t))
            R[j,i]=R[i,j].T
    G=sp.BlockMatrix([[Q(5 if i==j else 2,9)*R[i,j]
                       for j in range(6)]for i in range(6)]).as_explicit()
    return R,G


# Characteristic-polynomial identities used without positivity.
t,c=sp.symbols('t c')
f=(t-1)**3-Q(3,4)*(t-1)-c/4
assert sp.expand(f.subs(c,-1)-t*(t-Q(3,2))**2)==0
assert sp.expand(f.subs(c,1)-(t-2)*(t-Q(1,2))**2)==0
proper=t*(t-2)*(t-Q(1,2))**2*(t-Q(3,2))**4
complement=(t-Q(9,4))*(t-Q(1,4))*(t-Q(7,4))**2*(t-Q(3,4))**4
assert sp.expand(proper.subs(t,Q(9,4)-t)-complement)==0
assert sp.expand(f.subs(t,Q(3,4)))==Q(11,64)-c/4
assert f.subs({t:Q(3,4),c:Q(11,16)})==0

# Exact scalar part of one unused triangle of quaternion lifts.
a2=Q(5,32)
assert 4*a2-1==-Q(3,8)
for epsilon in (1,-1):
    scalar_squared=a2*Q((11+27*epsilon)**2,256)
    trace=4*scalar_squared-1
    assert trace==(-Q(3,8) if epsilon==-1 else Q(1293,512))

five_traces=[]
matrices=[]
for chirality in (1,-1):
    for epsilon in (1,-1):
        R,G=normal_form(chirality,epsilon)
        assert G==G.T and sp.trace(G)==10
        for i in range(6):
            for j in range(6):
                assert clean(R[i,j]*R[j,i])==I
                assert sp.expand(R[i,j].det())==1
        for j in range(1,6):
            assert clean(sum((R[k,j] for k in range(1,6)if k!=j),sp.zeros(3)))==-I/2
        defect=clean(G*G-G)
        if epsilon==1:
            assert defect!=sp.zeros(18)
            assert sp.expand(sp.trace(R[1,2]*R[2,3]*R[3,1]))==Q(1293,512)
            assert sp.expand(sp.trace(defect*defect))==Q(1225,864)
            continue
        assert defect==sp.zeros(18)
        for i in range(6):
            for j in range(i+1,6):
                for k in range(j+1,6):
                    assert sp.expand(sp.trace(R[i,j]*R[j,k]*R[k,i]))==-Q(3,8)
        cycle=(0,1,2,3,4)
        M=I
        for i,j in zip(cycle,cycle[1:]+cycle[:1]):
            M=clean(M*R[i,j])
        value=sp.expand(-sp.trace(M)/32)
        five_traces.append(value)
        matrices.append(G)

expected={-Q(39,2048)+Q(45,2048)*r,
          -Q(39,2048)-Q(45,2048)*r}
assert set(five_traces)==expected
assert {sp.expand(canonical.K.to_sympy(canonical.five_trace(cycle,8)))
        for cycle in ([0,1,2,3,4],[0,1,2,4,3])}==expected


def encode(x):
    x=sp.expand(x)
    b=x.coeff(r)
    a=sp.expand(x-b*r)
    assert a.is_Rational and b.is_Rational
    return [str(a),str(b)]

report=dict(passed=True,field='Q(sqrt(5))',
            coefficient_order=['1','sqrt(5)'],
            scope='Real orthogonal frames and complex symmetric-bilinear tight frames',
            ordered_classes=2,unordered_classes=1,
            permitted_edge_sign=-1,
            excluded_triangle_trace='1293/512',
            required_triangle_trace='-3/8',
            excluded_projection_defect_squared='1225/864',
            ordered_five_projector_traces=[encode(x)for x in five_traces],
            rank10_projections=[[[encode(x)for x in G.row(i)]for i in range(18)]for G in matrices])
Path(__file__).with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
print('The two tetrahedron chiralities with edge sign -1 give exact rank10/rank8 projection pairs.')
print('Edge sign +1 has triangle trace 1293/512 instead of -3/8 and is excluded.')
print('Ordered five-projector traces:',*[str(x)for x in five_traces])
print('Both ordered classes match the canonical model up to odd relabelling; there is one unordered class.')
