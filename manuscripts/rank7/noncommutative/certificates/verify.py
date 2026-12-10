"""Verify the short-frame counts, integrality conditions and terminal fusion ring.

Run python verify.py in this directory, or python path/to/verify.py elsewhere.
Only Python's standard library is required.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
import json
from math import isqrt, lcm
from pathlib import Path

from frames import (DUAL, INDICES, admissible_conductors, enumerate_frames, enumerate_projection_frames,
                    quadratic_discriminants, rational_sqrt, squarefree_part)


def square_coefficient(frame, j):
    """Constant and slope of [U_2 squared : U_j] from Cayley-Hamilton."""
    a, w = frame.projection, frame.direction
    t, scalar = frame.trace, frame.scalar
    gram = frame.gram
    determinant = Fraction(t[2]**2 - gram[2][2], 2)
    constant = (frame.mass*a[2]**2*a[j]
                + (2*a[2]*w[2]*w[j] + a[j]*w[2]**2) / frame.norm
                + Fraction(scalar[2]**2*scalar[j], frame.f)
                + (t[2]*gram[2][j] - determinant*t[j]) / frame.b)
    slope = Fraction(w[2]**2*w[j], frame.norm) / frame.mass
    assert (constant, slope) == frame.averaged_triple(2, 2, j)
    return constant, slope


def height_filter(frame, conductor):
    mass, norm = frame.mass, frame.norm
    if rational_sqrt(Fraction(norm, frame.f) / mass) is None:
        return None, []
    congruences = []
    for i, j, k in combinations_with_replacement(range(1, 7), 3):
        constant, slope = frame.averaged_triple(i, j, k)
        multiplier = 2 if i < j < k and k >= 5 else 1
        congruences.append((multiplier*constant, multiplier*slope))

    def satisfies_congruences(height):
        return all((constant + height*slope).denominator == 1 for constant, slope in congruences)

    if conductor * mass**2 > 1:
        norm_bound = 4 / (mass**2 - Fraction(1, conductor))
        height_squared = (norm_bound - 4/mass**2) * mass**3 / norm
        max_height = isqrt(int(height_squared)) if height_squared >= 0 else -1
        heights = []
        for k in range(1, max_height + 1):
            index_squared = ((k/mass)**2 + 4/(mass*norm)) / conductor
            if index_squared.denominator != 1 or isqrt(index_squared.numerator)**2 != index_squared:
                continue
            if satisfies_congruences(k):
                heights.append(k)
        return None, heights
    period = lcm(*(slope.denominator for _, slope in congruences))
    return period, [k for k in range(period) if satisfies_congruences(k)]


def verify_indicator_bounds(survivors):
    """Check the common third-indicator exclusion and all four short frames."""
    assert [frame.mass for frame, _ in survivors] == [Fraction(3, 10)] * 4
    short_rows = [(f.scalar[1:6], f.trace[1:6], f.direction[1:6], k) for f, k in survivors]
    assert short_rows == [
        ((-1, 0, 0, 1, -1), (0, -1, -1, 0, 1), (2, 1, 1, 4, 1), 34),
        ((-1, -1, -1, 1, 0), (0, 1, 1, 0, -1), (2, 1, 1, 4, 1), 16),
        ((-1, 1, 1, 1, 0), (0, -1, -1, 0, 1), (4, 1, 1, 2, 1), 20),
        ((-1, 0, 0, 1, 1), (0, 1, 1, 0, -1), (4, 1, 1, 2, 1), 2),
    ]
    # The normalized trace of a primitive 3^e-th root and of its cube.
    third_primary = [(1, 1), (Fraction(-1, 2), 1), (0, Fraction(-1, 2)), (0, 0)]
    assert max(abs(4*first - third) for first, third in third_primary) == 3
    constants = [Fraction(-13, 18), Fraction(7, 9), Fraction(-7, 9), Fraction(13, 18)]
    for (frame, residue), constant in zip(survivors, constants):
        assert frame.norm == 24 and frame.direction[2] == 1
        assert frame.mass*frame.projection[2] + Fraction(frame.scalar[2], frame.f) + Fraction(frame.trace[2], frame.b) == 0
        offset, slope = square_coefficient(frame, 2)
        assert (offset, slope) == (constant, Fraction(5, 36))
        assert [k for k in range(36) if (offset + k*slope).denominator == 1] == [residue]
        assert residue >= 2
        # Multiplying the squared moment bound by (x-x')^2 yields 20k^2+1.
        assert Fraction(9, 5) / frame.mass**2 == 20
        assert Fraction(9, 5)*4 / (frame.mass*frame.norm) == 1
        # For k >= 2, 20 k^2+1 <= (9k/2)^2; the bound k/4 <= n_2 follows.
        assert (Fraction(81, 4) - 20)*2**2 == 1
        assert Fraction(1, 4) - slope == Fraction(1, 9)
        assert 9*constant <= 7
    assert [k for _, residue in survivors for k in range(1, 8) if k % 36 == residue] == [2]
    print("The third-indicator bound leaves only height k=2 in the fourth frame.")


def verify_candidate(frame):
    published = json.loads(Path(__file__).with_name("candidate.json").read_text())
    assert isinstance(published, list) and len(published) == 7
    assert all(isinstance(row, list) and len(row) == 7 for row in published)
    assert all(isinstance(cell, list) and len(cell) == 7 for row in published for cell in row)
    # Frame U_i corresponds to published X_j with j given by the entry at i.
    frame_to_published = (0, 6, 1, 2, 5, 3, 4)
    table = [[[published[i][j][k] for k in frame_to_published]
              for j in frame_to_published] for i in frame_to_published]
    # Pairs represent coefficients of 1 and phi, where phi^2 = 1 + phi.
    dimensions = ((1, 0), (8, 12), (1, 3), (1, 3), (3, 6), (2, 3), (2, 3))

    def multiply(first, second):
        a, b = first
        c, d = second
        return a*c + b*d, a*d + b*c + b*d

    # At height two the positive root of the height equation is 11/6 + 3 phi.
    x = (Fraction(11, 6), 3)
    conjugate_x = (x[0] + x[1], -x[1])
    assert 2*x[0] + x[1] == 2/frame.mass
    assert multiply(x, conjugate_x) == (-1/(frame.mass*frame.norm), 0)
    for i, (a, b) in enumerate(dimensions):
        w = frame.direction[i]
        assert (frame.projection[i] + x[0]*w, x[1]*w) == (a, b)
        regular_trace = sum(table[i][j][j] for j in INDICES)
        assert regular_trace == 2*a + b + frame.scalar[i] + 2*frame.trace[i]

    for i, j in product(INDICES, repeat=2):
        cell = table[i][j]
        assert all(type(n) is int and n >= 0 for n in cell)
        assert cell[0] == int(j == DUAL[i])
        assert table[0][i][j] == table[i][0][j] == int(i == j)
        assert sum(cell[k]*frame.scalar[k] for k in INDICES) == frame.scalar[i]*frame.scalar[j]
        assert sum(table[i][DUAL[j]][k]*frame.trace[k] for k in INDICES) == frame.gram[i][j]
        assert tuple(sum(cell[k]*dimensions[k][h] for k in INDICES) for h in (0, 1)) == multiply(dimensions[i], dimensions[j])
        for k in INDICES:
            assert cell[k] == table[DUAL[j]][DUAL[i]][DUAL[k]] == table[j][DUAL[k]][DUAL[i]]
            constant, slope = frame.averaged_triple(i, j, DUAL[k])
            assert cell[k] + table[j][i][k] == 2 * (constant + 2*slope)
    for i, j, k, h in product(INDICES, repeat=4):
        assert sum(table[i][j][m]*table[m][k][h] for m in INDICES) == sum(
            table[j][k][m]*table[i][m][h] for m in INDICES)
    assert any(table[i][j] != table[j][i] for i, j in product(INDICES, repeat=2))
    assert max(n for matrix in table for cell in matrix for n in cell) == table[1][1][1] == 19
    squares = [multiply(x, x) for x in dimensions]
    assert tuple(map(sum, zip(*squares))) == (300, 480)
    print("Candidate: associativity, duality, based trace, all scalar rows, matrix traces and trace Gram matrix verified.")


def main():
    expected_counts = {(4,5,5): 4, (4,8,8): 4, (4,20,5): 4}
    counts, survivors = Counter(), []
    # Retain the original projection search and its broader bounds as an independent check.
    broad = {(b,f,c) for c in quadratic_discriminants(49)
             for f in range(3,23) for b in range(4,15)
             if c % squarefree_part(f) == 0
             and 11*c*(b*(f-1)-2*f)**2 <= 15*b*b*f*f}
    assert len(broad) == 28
    admissible = set()
    for b,f,c in broad:
        scale = lcm(b,f)
        minimum_norm = max(11*c, squarefree_part(c*f)*scale**2)
        mass = 1 - Fraction(1,f) - Fraction(2,b)
        if mass**2 <= Fraction(1,c) + Fraction(4,minimum_norm):
            admissible.add((b,f,c))
    ranges = {
        5: {4:6, 5:5, 9:4, 16:4, 20:4}, 8: {4:5, 8:4},
        12: {3:6, 4:4}, 13: {4:4}, 17: {4:4}, 21: {3:4},
        24: {3:4}, 33: {3:4},
    }
    assert admissible == {(b,f,c) for c, row in ranges.items()
                          for f, maximum in row.items() for b in range(4, maximum+1)}
    assert len(admissible) == 20

    alternate = {}
    for b,f in sorted({(b,f) for b,f,c in broad}):
        frames = list(enumerate_projection_frames(b,f))
        for c in (c for b0,f0,c in broad if (b0,f0) == (b,f)):
            if frames:
                alternate[b,f,c] = frames
    assert {key:len(value) for key,value in alternate.items()} == {
        **expected_counts, (6,3,12):2, (6,5,5):2, (7,4,5):2}
    old_height_bounds = {(6,3,12): Fraction(1,3), (6,5,5): Fraction(1,4),
                         (7,4,5): Fraction(16,61)}
    for key, bound in old_height_bounds.items():
        conductor = key[2]
        for frame in alternate[key]:
            maximum = 4*frame.mass / (frame.norm*(conductor*frame.mass**2 - 1))
            assert maximum == bound < 1 and height_filter(frame, conductor)[1] == []
    difference_witnesses = {8: [], 20: []}
    for b in range(4, 7):
        for f in range(3, 21):
            conductors = admissible_conductors(b, f)
            assert set(conductors) == {c for b0,f0,c in admissible if (b0,f0) == (b,f)}
            if not conductors:
                continue
            frames = list(enumerate_frames(b, f))
            reference = next((v for (b0,f0,c),v in alternate.items() if (b0,f0) == (b,f)), [])
            assert frames == [fr for fr in reference if rational_sqrt(fr.norm/(fr.mass*f)) is not None]
            for frame in frames:
                for conductor in conductors:
                    counts[b, f, conductor] += 1
                    if b == 4 and f in difference_witnesses:
                        if f == 8:
                            i, j = 1, 4
                        else:
                            i = 2
                            j, = (j for j in (1,4) if frame.direction[j] == frame.direction[i])
                        ci, si = square_coefficient(frame, i)
                        cj, sj = square_coefficient(frame, j)
                        assert si == sj
                        difference_witnesses[f].append(ci-cj)
                    period, residues = height_filter(frame, conductor)
                    if residues:
                        assert (b, f, conductor, period, frame.norm) == (4, 5, 5, 36, 24)
                        assert len(residues) == 1
                        survivors.append((frame, residues[0]))
    assert difference_witnesses == {
        8: [Fraction(x,2) for x in (1,-1,-1,1)],
        20: [Fraction(x,4) for x in (-3,-3,3,3)],
    }
    assert counts == expected_counts and sum(counts.values()) == 12
    print("Counts by (matrix codegree, scalar codegree, conductor):", sorted(counts.items()))
    assert [residue for _, residue in survivors] == [34, 16, 20, 2]
    verify_indicator_bounds(survivors)
    verify_candidate(survivors[-1][0])


if __name__ == "__main__":
    main()
