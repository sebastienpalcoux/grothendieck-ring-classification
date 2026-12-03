"""Exact harmonic-cap, representation-multiplicity, and quadratic-kernel checks."""
from pathlib import Path
from runpy import run_path
from collections import Counter
from math import prod

here=Path(__file__).resolve().parent
n=run_path(str(here/'exact_null_caps.py'))
counts=Counter()
for e,multiplicity in [(1,2),(3,1),(5,2)]:
    for orbit in n['n']['real_generators'](e):
        seed=next(iter(orbit))
        typ=tuple(sum(x//2==j for x in seed)for j in range(4))
        counts[typ]+=multiplicity
        for (r,s,t,u),phase in orbit.items():
            if r//2==t//2:
                assert orbit.get((t^1,s,r^1,u))==(phase+6*(1+r%2+t%2))%12
            if s//2==u//2:
                assert orbit.get((r,u^1,t,s^1))==(phase+6*(1+s%2+u%2))%12
            if r//2==u//2:
                assert orbit.get((u^1,s,t,r^1))==(phase+6*(1+r%2+u%2))%12
            if s//2==t//2:
                assert orbit.get((r,t^1,s^1,u))==(phase+6*(1+s%2+t%2))%12
expected={(4,):2,(3,1):2,(2,2):5,(2,1,1):5,(1,1,1,1):10}
by_partition=Counter()
for typ,dimension in counts.items():
    partition=tuple(sorted((k for k in typ if k),reverse=True))
    assert dimension==expected[partition]*prod(k+1 for k in typ)
    by_partition[partition]+=dimension
print('EXACT ROTATED CAP IDENTITIES PASS')
print('representation dimensions by partition',dict(sorted(by_partition.items(),reverse=True)))
assert sum(by_partition.values())==1382

# Six times the bilinear kernel of the quadratic pentagon RHS, after raising
# the three type-j indices on each side. Its order is000,001,...,111.
Q6=[
 [0,0,0,0,0,0,0,0],
 [0,0,0,-1,0,1,0,0],
 [0,0,0,1,0,0,-1,0],
 [0,-1,1,0,0,0,0,0],
 [0,0,0,0,0,-1,1,0],
 [0,1,0,0,-1,0,0,0],
 [0,0,-1,0,1,0,0,0],
 [0,0,0,0,0,0,0,0],
]
sym=[[int(i.bit_count()==j)for j in range(4)]for i in range(8)]
assert all(sum(Q6[i][k]*sym[k][j]for k in range(8))==0 for i in range(8)for j in range(4))
assert all(sum(sym[k][j]*Q6[k][i]for k in range(8))==0 for i in range(8)for j in range(4))
print('EXACT QUADRATIC KERNEL ANNIHILATES Sym^3 ON BOTH SIDES')
