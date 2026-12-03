"""Fields of moduli, Galois orbits and fourth indicators at the common quartic frontier."""
from verify_ising_boundary import *

for U in [branch,Q@branch//2]:
    fourth=U@xi[4*exps%48,ids[0]]
    assert np.array_equal(fourth.sum(axis=0),48*(12*one-6*roots[12]))
assert np.count_nonzero(exps==8)==2 and np.count_nonzero(exps==40)==0
stabilizer=[]
for j in range(48):
    if np.gcd(j,48)!=1:continue
    images=roots[j*np.arange(16)%48]
    if np.array_equal(Ds@images,Ds):stabilizer.append(j)
assert stabilizer==[1,23,25,47]
pi=[0,1,2,3,10,11,6,7,8,9,4,5,14,15,12,13,16,17,18,19,20,21,25,24,23,22,26,27,28,29,30,31,32,33,34,35,38,39,36,37]
assert sorted(pi)==list(range(40))
assert np.array_equal(25*exps%48,exps[pi])
assert np.array_equal(E@roots[25*np.arange(16)%48],E[np.ix_(pi,pi)])
print('Fourth-indicator sums 12-6i, eight Galois data, two inverse twists absent, and h=25 symmetry verified exactly.')
