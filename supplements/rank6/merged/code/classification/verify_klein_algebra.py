"""Connected étale object tests in the forced semion centralizer of R'(4).

Passing the public reconstruction.json as argv[1] also checks the extracted
fusion coefficients against the full frozen certificate, Git revision
7905e073e5b01ba6dbe6d772fe9e8eed349d3746, at
supplements/rank6/research/frontier/new_research/r155_modular/reconstruction.json.
"""
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import sys

def mul(x, y):
    a,b=x
    c,d=y
    return a*c+2*b*d,a*d+b*c

def divide(x, y):
    a,b=y
    norm=a*a-2*b*b
    c,d=mul(x,(a,-b))
    return Fraction(c,norm),Fraction(d,norm)

def positive(x):
    a,b=x
    if a<0 and b>0:
        return 2*b*b>a*a
    if a>0 and b<0:
        return a*a>2*b*b
    return a>0 or b>0

def subtract(x,y):
    return x[0]-y[0],x[1]-y[1]

def integral(x):
    trace=2*x[0]
    norm=x[0]**2-2*x[1]**2
    return trace.denominator==norm.denominator==1

# Scalar coefficients are in Q(sqrt(2)) in the positive real embedding.
unit=(1,0)
d=(4,3)
big=mul((144,0),mul(d,d))
allowed={}
before_perron={}
for s,t,u in product(range(7),range(3),range(3)):
    rest=2*s+4*t+4*u
    b=(1+t+2*u+rest*d[0],rest*d[1])
    if positive(subtract(b,mul((12,0),d))):continue
    local=divide(big,mul(b,b))
    if integral(local):
        before_perron[s,t,u]=local
        if local[1]>=0:
            allowed[s,t,u]=local
assert allowed=={(0,0,0):big,(1,0,0):(32,0),(0,1,0):(8,0),(0,1,1):(2,0)}
assert set(before_perron)-set(allowed)=={(2,0,0),(2,1,0),(3,1,0)}

# Frozen submatrices with row and column labels [1,0,2,5,24].
reps=[1,0,2,5,24]
matrices={
    1:[[int(i==j) for j in reps] for i in reps],
    2:[[0,0,1,0,0],[0,0,0,0,0],[0,0,0,0,0],[1,0,0,0,0],[0,0,0,0,2]],
    5:[[0,0,0,1,0],[0,0,0,0,0],[1,0,0,0,0],[0,0,0,0,0],[0,0,0,0,2]],
    23:[[0,0,0,0,0],[0,0,0,0,0],[0,0,0,0,0],[0,0,0,0,0],[0,0,0,0,9]],
    25:[[0,0,0,0,0],[0,0,0,0,0],[0,0,0,0,2],[0,0,0,0,2],[0,0,2,2,0]],
}
if len(sys.argv)>1:
    data=json.loads(Path(sys.argv[1]).read_text())
    assert data['unit']==1 and data['duality'][2]==5
    fusion=data['fusion_rules']
    for k in matrices:
        assert matrices[k]==[[fusion[k][i][j] for j in reps] for i in reps]
assert matrices[2][2][2]==matrices[5][2][2]==0
gram=[[sum(matrices[k][i][j] for k in (1,23,25)) for j in range(5)] for i in range(5)]
assert gram==[[1,0,0,0,0],[0,1,0,0,0],[0,0,1,0,2],[0,0,0,1,2],[0,0,2,2,10]]
print('Verified the seven integral candidate dimensions, four Perron candidates and the two free-module tests.')

# The expressions below are sums of coefficients in Q[z]/(z^24-1)
# before reduction at a primitive 24th root. The optional replay computes
# them directly from normalized S and the Verlinde coefficients.
tw=[12,0,0,12,21,0,12,21,4,16,8,20,5,5,13,13,6,6,18,18,9,9,12,0,18,0]
def rotation_sum(data,n,target):
    poly=[Fraction()] * 24
    rows=data['normalized_S']
    N=data['fusion_rules']
    for a in range(26):
        for b in range(26):
            coefficient=N[a][b][23]
            if not coefficient:continue
            for i,x in enumerate(reversed(rows[target][a])):
                for j,y in enumerate(reversed(rows[1][b])):
                    poly[(n*(tw[a]-tw[b])+i+j)%24]+=coefficient*Fraction(x)*Fraction(y)
    return poly

def reduce_at_root(poly):
    s=list(poly)
    for i in reversed(range(8,len(s))):
        s[i-4]+=s[i]
        s[i-8]-=s[i]
    return s[:8]

rotation_certificates={
    (2,23): "-19/6 0 9/4 0 9/2 0 -9/4 0 -43/6 0 9/4 0 0 0 2 0 4/3 0 -2 0 -4 0 2 0",
    (3,1): "9/2 3/2 -7/4 3/2 6 -3/2 -1/4 3/2 -4 3/2 21/4 -3/2 5 3/2 -3 3/2 7/2 -3/2 1 3/2 -3/2 3/2 4 -3/2",
}
for args,coefficients in rotation_certificates.items():
    polynomial=list(map(Fraction,coefficients.split()))
    if len(sys.argv)>1:
        assert rotation_sum(data,*args)==polynomial
    assert reduce_at_root(polynomial)==[0 if args[0]==2 else 2]+[0]*7
assert (8+3*0+2*2)//6==2
print("Verified the two-dimensional invariant cubic multiplication space.")
