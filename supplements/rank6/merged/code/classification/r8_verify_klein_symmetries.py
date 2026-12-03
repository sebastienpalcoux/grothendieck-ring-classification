"""Based symmetries and tensor generators of the rank-26 Klein datum."""
from collections import defaultdict
from itertools import permutations, product
from pathlib import Path
import json

here = Path(__file__).resolve().parent
paths = [here / "klein_rank26_reconstruction.json",
         here / "source" / "classification" / "klein_rank26_reconstruction.json"]
data = json.loads(next(p for p in paths if p.is_file()).read_text())
N = data["fusion_rules"]
dual = data["duality"]
S = data["normalized_S"]
twist = [12,0,0,12,21,0,12,21,4,16,8,20,5,5,13,13,6,6,18,18,9,9,12,0,18,0]
K = (0,1,2,3,5,6,8,9,10,11,16,17,18,19,22,23)
B = tuple(range(26))

def closure(a):
    labels = {1, a}
    while True:
        generated = labels.union(dual[i] for i in labels)
        for i, j in product(labels, repeat=2):
            generated.update(k for k, n in enumerate(N[i][j]) if n)
        if generated == labels:
            return labels
        labels = generated

def permutations_of_datum(labels, sign):
    inputs, targets = defaultdict(list), defaultdict(list)
    for j in labels:
        dimension_key = tuple(S[1][j])
        inputs[twist[j], dimension_key].append(j)
        targets[sign*twist[j] % 24, dimension_key].append(j)
    if {k:len(v) for k,v in inputs.items()} != {k:len(v) for k,v in targets.items()}:
        return set()
    output = set()
    for choices in product(*(permutations(targets[k]) for k in inputs)):
        p = {i:j for block, perm in zip(inputs.values(), choices) for i,j in zip(block,perm)}
        if all(N[i][j][k] == N[p[i]][p[j]][p[k]] for i,j,k in product(labels,repeat=3)):
            output.add(tuple(p[i] for i in labels))
    return output

def swap_permutation(labels, pairs):
    p = {i:i for i in labels}
    for a,b in pairs:
        p[a],p[b] = p[b],p[a]
    return tuple(p[i] for i in labels)

k_twist = permutations_of_datum(K, 1)
k_reverse = permutations_of_datum(K, -1)
b_twist = permutations_of_datum(B, 1)
assert k_twist == {K,tuple(dual[i] for i in K)}
r = [(8,11),(9,10),(16,19),(17,18)]
s = [(2,5),(3,6),(8,11),(9,10),(16,18),(17,19)]
assert k_reverse == {swap_permutation(K,r),swap_permutation(K,s)}
generators = [[(12,13)], [(14,15)], [(2,5),(3,6),(4,7),(16,17),(18,19),(20,21)]]
assert b_twist == {swap_permutation(B,[pair for gen,on in zip(generators,mask) if on for pair in gen])
                   for mask in product((False,True),repeat=3)}
assert not permutations_of_datum(B,-1)
assert all(closure(i)==set(K) for i in set(K)-{0,1})
assert all(closure(i)==set(B) for i in set(B)-set(K))
print("Verified all eight symmetries of the rank-26 datum, both symmetries and both reversals of its rank-16 fermion centralizer, and all fusion subrings.")
