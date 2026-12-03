"""Independent exact verification of Izumi(8.15)--(8.23), both Gram sides.

Standard library only.  Input is the exact 64-basis coefficient JSON.  Every
calculation below uses Python integers after clearing a stated common
denominator; there is no modular arithmetic, floating-point tolerance,
or numerical array dependency in the verification.
"""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import lcm
import json,sys,time

HERE=Path(__file__).resolve().parent
DEFAULT=HERE/'exact_izumi_tensor.json'
if not DEFAULT.exists():DEFAULT=HERE.parent/'theory/exact_izumi_tensor.json'
SOURCE=Path(sys.argv[1])if len(sys.argv)>1 else DEFAULT
DATA=json.loads(SOURCE.read_text())
assert DATA['basis']=='r^a s^b h^c i^d t^e x^f; index=a+2b+4c+8d+16e+32f'
assert DATA['relations']==dict(r2='5',s2='3',h2='(r-2)/15',i2='-1',t2='10+2r',x2='(-120+60r+s(3r-5)t)/480')
ZERO=(0,)*64
MONOMIAL_DENOMINATOR=7200


@lru_cache(None)
def reduce_monomial(exponents):
    e=list(exponents)
    over=next((j for j in range(5,-1,-1)if e[j]>=2),None)
    if over is None:
        return ((sum(v<<j for j,v in enumerate(e)),F(1)),)
    e[over]-=2
    if over==0:terms=[(F(5),())]
    elif over==1:terms=[(F(3),())]
    elif over==2:terms=[(F(1,15),(0,)),(F(-2,15),())]
    elif over==3:terms=[(F(-1),())]
    elif over==4:terms=[(F(10),()),(F(2),(0,))]
    else:terms=[(F(-1,4),()),(F(1,8),(0,)),
                (F(1,160),(0,1,4)),(F(-1,96),(1,4))]
    out={}
    for scalar,extra in terms:
        ee=e.copy()
        for j in extra:ee[j]+=1
        for j,a in reduce_monomial(tuple(ee)):
            out[j]=out.get(j,F(0))+scalar*a
    return tuple((j,a)for j,a in sorted(out.items())if a)


TABLE=[]
for a in range(64):
    row=[]
    for b in range(64):
        e=tuple(((a>>j)&1)+((b>>j)&1)for j in range(6))
        values=[]
        for k,x in reduce_monomial(e):
            y=x*MONOMIAL_DENOMINATOR;assert y.denominator==1
            values.append((k,y.numerator))
        row.append(tuple(values))
    TABLE.append(row)

D=1
raw=[[F(x)for x in row]for row in DATA['values']]
for row in raw:
    for x in row:D=lcm(D,x.denominator)
assert D==480
VALUES=[tuple(int(x*D)for x in row)for row in raw]
SPARSE=[tuple((j,x)for j,x in enumerate(row)if x)for row in VALUES]
CONJ=[tuple(-x if j&8 else x for j,x in enumerate(row))for row in VALUES]
B=DATA['indices']
assert len(B)==5

def at(g,r,s,t,u):return B[g%5][r][s][t][u]


def rational_basis(j):
    v=[F(0)]*64;v[j]=F(1);return tuple(v)

def radd(x,y):return tuple(a+b for a,b in zip(x,y))
def rscale(x,c):return tuple(a*c for a in x)
def rconj(x):return tuple(-a if j&8 else a for j,a in enumerate(x))
def rmul(x,y):
    out=[F(0)]*64
    for a,xx in enumerate(x):
        if not xx:continue
        for b,yy in enumerate(y):
            if not yy:continue
            c=xx*yy/MONOMIAL_DENOMINATOR
            for k,z in TABLE[a][b]:out[k]+=c*z
    return tuple(out)

one=rational_basis(0);rr=rational_basis(1);it=rational_basis(24);is3=rational_basis(10)
q=rscale(radd(radd(rr,rscale(one,-1)),it),F(1,4))
qp=[one]
for k in range(5):qp.append(rmul(qp[-1],q))
assert qp[5]==one
cplus=rscale(radd(one,is3),F(1,2));cminus=rconj(cplus)
c=[cplus]*4+[cminus]*4
SCALAR_DENOMINATOR=80
scalars=[];scalar_lookup={}

def scalar_id(v):
    if v not in scalar_lookup:
        coeff=[]
        for j,x in enumerate(v):
            y=x*SCALAR_DENOMINATOR;assert y.denominator==1
            if y:coeff.append((j,y.numerator))
        scalar_lookup[v]=len(scalars);scalars.append(tuple(coeff))
    return scalar_lookup[v]

fourier=[scalar_id(rscale(rmul(qp[k],rr),F(1,5)))for k in range(5)]
pure=[scalar_id(qp[k])for k in range(5)]
rot=[[scalar_id(rmul(c[u],qp[2*g*g%5]))for u in range(8)]for g in range(5)]
anti=[[[scalar_id(rmul(rmul(rconj(c[t]),c[r]),qp[2*g*g%5]))for t in range(8)]for r in range(8)]for g in range(5)]
barphase=[[scalar_id(rmul(c[t],rconj(c[r])))for t in range(8)]for r in range(8)]


@lru_cache(None)
def scalar_product(scalar,value):
    if value==0:return ZERO
    out=[0]*64
    for a,xx in scalars[scalar]:
        for b,yy in SPARSE[value]:
            factor=xx*yy
            for k,z in TABLE[a][b]:out[k]+=factor*z
    return tuple(out)


def require_zero(x,tag):
    if any(x):raise AssertionError(tag)

started=time.monotonic();counts={}
scale=SCALAR_DENOMINATOR*MONOMIAL_DENOMINATOR
for g in range(5):
 for r,s,t,u in product(range(8),repeat=4):
    lhs=[0]*64
    for h in range(5):
        term=scalar_product(fourier[g*h%5],at(h,r,s,t,u))
        for j,x in enumerate(term):lhs[j]+=x
    rhs=scalar_product(rot[g][u],at(g,s,t^1,r^1,u))
    sign=(-1)**(r+t)
    require_zero([x+sign*y for x,y in zip(lhs,rhs)],('8.15',g,r,s,t,u))
    src=at(g,r,s,t,u)
    rhs=scalar_product(pure[2*g*g%5],at(-g,t,s^1,r,u^1))
    require_zero([scale*x-(-1)**(s+u)*y for x,y in zip(CONJ[src],rhs)],('8.21',g,r,s,t,u))
    rhs=scalar_product(anti[g][r][t],at(-g,r^1,u,t^1,s))
    require_zero([scale*x-(-1)**(r+t)*y for x,y in zip(CONJ[src],rhs)],('8.22',g,r,s,t,u))
    rhs=scalar_product(barphase[r][t],at(g,t^1,u^1,r^1,s^1))
    require_zero([scale*x-(-1)**(r+s+t+u)*y for x,y in zip(VALUES[src],rhs)],('8.23',g,r,s,t,u))
for eq in ('8.15','8.21','8.22','8.23'):counts[eq]=5*8**4
inv_d=radd(rscale(one,-4),rscale(rr,F(9,5)))
for s,u in product(range(8),repeat=2):
    target=[int(a*D)*(s==u)for a in inv_d]
    for r in range(8):
        for j,x in enumerate(VALUES[at(0,r,s,r,u)]):target[j]+=x
    require_zero(target,('8.16',s,u))
for r,t in product(range(8),repeat=2):
    target=[int(a*D)*(r==t)for a in inv_d]
    for s in range(8):
        for j,x in enumerate(VALUES[at(0,r,s,t,s)]):target[j]+=x
    require_zero(target,('8.17',r,t))
counts['8.16']=counts['8.17']=64
counts['8.20']='vacuous: all chi_r are trivial'
print('All linear and conjugation equations8.15--8.17,8.20--8.23 passed exactly.',flush=True)


@lru_cache(None)
def conjugate_product(a,b):
    if a==0 or b==0:return ZERO
    out=[0]*64
    for i,xx in SPARSE[a]:
        if i&8:xx=-xx
        for j,yy in SPARSE[b]:
            factor=xx*yy
            for k,z in TABLE[i][j]:out[k]+=factor*z
    return tuple(out)

GD=D*D*MONOMIAL_DENOMINATOR
for g in range(5):
    M=[[at(g,r,s,t,u)for s in range(8)for u in range(8)]for r in range(8)for t in range(8)]
    for side in ('8.18','8.19'):
        sums={}
        rows=M if side=='8.18'else list(map(list,zip(*M)))
        for row in rows:
            support=[(j,x)for j,x in enumerate(row)if x]
            for j,a in support:
                for k,b in support:
                    if k<j:continue
                    value=conjugate_product(a,b)if side=='8.18'else conjugate_product(b,a)
                    total=sums.setdefault((j,k),[0]*64)
                    for z,x in enumerate(value):total[z]+=x
        for j in range(64):
            for k in range(j,64):
                total=sums.get((j,k),[0]*64)
                expected=[0]*64
                if j==k:expected[0]=GD//5
                if g==0 and j//8==j%8 and k//8==k%8:
                    for z,x in enumerate(inv_d):expected[z]-=int(x*GD)
                assert total==expected,(side,g,j,k)
        counts[side]=counts.get(side,0)+64*64
    print('Both64x64 Gram identities passed exactly for g=',g,flush=True)
report=dict(passed=True,source=SOURCE.name,exact_arithmetic='Python arbitrary-precision integers; all64 basis coefficients checked',
            coefficient_denominator=D,monomial_product_denominator=MONOMIAL_DENOMINATOR,
            scalar_denominator=SCALAR_DENOMINATOR,counts=counts,seconds=time.monotonic()-started)
HERE.joinpath('verify_exact_izumi_linear_gram.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2),flush=True)
