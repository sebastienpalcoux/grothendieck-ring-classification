"""Exact fusion bookkeeping for the first missing C5+40 braid-ladder rung.

This is a necessary-dimension check, not a categorification certificate.
No floating point arithmetic is used. The modular tensor is reconstructed by
running only the initial exact S/T/Verlinde portion of the Round 10 verifier.
"""
from pathlib import Path

# Works either in the package's classification/ directory or in a sibling
# research directory next to round10/.  No machine-specific paths are used.
here = Path(__file__).resolve().parent
candidates = (here, here.parent, here.parent / 'round10')
source = next(folder / 'verify_near40.py' for folder in candidates
              if (folder / 'verify_near40.py').is_file())
ns = {'__file__': str(source)}
exec(source.read_text().split('# Forgetful map')[0], ns)
N = ns['fusion']
U = 4
rank = len(N)

def multiply(a, b):
    return [sum(a[i] * b[j] * N[i][j][k]
                for i in range(rank) for j in range(rank))
            for k in range(rank)]

u = [int(i == U) for i in range(rank)]
powers = [[int(i == 0) for i in range(rank)]]
for n in range(1, 7):
    powers.append(multiply(powers[-1], u))

assert powers[2] == [1, 0, 1, 1, 0, 0] + [1] * 12
assert powers[3] == [0, 40, 40, 40, 15, 54] + [6] * 12
assert powers[4] == [15, 1590, 1605, 1605, 152, 1728] + [429] * 12
assert [powers[n][0] for n in range(1, 7)] == [0, 1, 0, 15, 152, 8373]
assert powers[6][0] == sum(m*m for m in powers[3])

# B4 output a fixed cubic P1. The third generator is block diagonal in
# the first-pair simple channel e; this gives the sizes of F_P1^{eUU}.
p = 6
pair_labels = [i for i, n in enumerate(powers[2]) if n]
blocks = {e: sum(N[e][U][y] * N[y][U][p] for y in range(rank))
          for e in pair_labels}
assert blocks == {0: 1, 2: 80, 3: 80, 6: 26,
                  **{i: 22 for i in range(7, 18)}}
assert sum(blocks.values()) == 429

# Ranks of cap projections on the n-punctured vacuum space follow by
# cancelling a cup-cap pair. For disjoint caps on six punctures the rank
# is the dimension of the vacuum space on the two remaining strands.
assert powers[5-2][0] == 0
assert powers[6-2][0] == 15
assert powers[6-4][0] == 1

print('Vacuum dimensions for n=1,...,6:', [powers[n][0] for n in range(1, 7)])
print('Four-strand output dimensions:', powers[4])
print('Fixed cubic-output F^{eUU} block sizes:', blocks)
print('Five-puncture caps have rank 0; six-puncture caps have rank 15.')
print('Products of two disjoint six-puncture cap projections have rank 1.')
print('This certificate establishes dimensions only, not pentagon compatibility.')
