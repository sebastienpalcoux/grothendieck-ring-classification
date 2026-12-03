"""Finite golden (4,4,8,N) endpoints and their third-indicator obstructions."""
from collections import Counter
from fractions import Fraction as F
from verify_golden_four_endpoints import prefix_frames, frame, admissible_parities
from verify_golden_four_profiles import coefficient


def run():
    rows = prefix_frames((4, 4, 8), 359, (2, 10), details=True)
    survivors = Counter()
    for (N, Q, residue), frames in rows.items():
        s = F(3, 8) - F(1, N)
        if not admissible_parities(s, Q, residue, 3):
            continue
        for groups, h, w in frames:
            survivors[N, Q, residue] += 1
            four_type, _, imaginary = groups[0]
            constants = []
            for i in range(1, 6):
                if w[i] != 1 or (four_type < 0 and imaginary[i]):
                    continue
                structure = coefficient(i, i, i, groups, (4, 8, N), h, w, Q, s, residue)
                constants.append(structure - residue)
            assert constants and min(constants) <= F(261, 49)
            assert s * Q >= F(49, 20)
    assert survivors == {(40, 28, F(16,49)): 4, (40, 28, F(33,49)): 4,
                         (40,  7, F(19,49)): 2, (40,  7, F(30,49)): 2}
    print('12 golden N=40 frames have a selfdual unit-direction coordinate with cubic multiplicity less than the third indicator.')


if __name__ == '__main__':
    run()
