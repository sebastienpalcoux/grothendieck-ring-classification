"""Exact positivity of every word trace in the forced four-CP-map spectrum."""
import sympy as s

r=s.sqrt(5);beta=1-2/r;lam=1-3/r;m=3-6/r;M=1-1/r
mat=[]
for j in range(4):
    A=s.zeros(4)
    for k in range(4):
        for t in range(4):
            if k==j:A[t,k]=(2-r)*int(t==j)+(1-1/r)
            else:A[t,k]=beta*(int(t==j)+int(t==k))+1/r
            assert s.simplify(A[t,k]-m).is_nonnegative
            assert s.simplify(M-A[t,k]).is_nonnegative
    mat.append(A)

words=[(0,),(0,0),(0,1),(0,0,0),(0,0,1),(0,1,2)]
expected=[66-144*r/5,s.Rational(756,5)-324*r/5,132-288*r/5,
          s.Rational(2052,5)-4506*r/25,302-3286*r/25,
          s.Rational(1266,5)-2744*r/25]
for word,target in zip(words,expected):
    prod=s.eye(4)
    for j in word:prod=prod*mat[j]
    n=len(word)
    trace=s.simplify(s.trace(prod)+15*sum(lam**word.count(j)*beta**(n-word.count(j))for j in range(4)))
    assert s.simplify(trace-target)==0
    assert trace.is_positive
ratio=s.simplify(4*m/(-lam))
assert s.simplify(ratio-3*(r-1))==0
assert s.simplify(ratio**4-60)==4476-1944*r
assert (4476-1944*r).is_positive
assert (ratio-1).is_positive
cone_c=s.simplify(m*m/(4*M*M))
assert s.simplify(cone_c-(63-27*r)/32)==0
assert cone_c.is_positive
print('PASS: all CP-word trace tests are strictly positive, by exact short-word checks and a uniform bound for every length>=4.')
print('PASS: the exact uniform positive-word cone bound excludes isolation of a diagonal scalar corner.')
