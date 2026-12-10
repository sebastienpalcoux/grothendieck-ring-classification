"""Serialize and check the three multiplication tensors, in manuscript order."""
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
LABELS = range(7)


def integral_table(a):
    # Indices 0,1,2 label the group, 3,4,5 its nonfixed orbit, and 6 the fixed point.
    tensor = []
    for i in LABELS:
        row = []
        for j in LABELS:
            coeff = [0] * 7
            if i < 3 and j < 3:
                coeff[(i + j) % 3] = 1
            elif 6 in (i, j) and min(i, j) < 3:
                coeff[6] = 1
            elif i < 3:
                coeff[3 + (j - 3 + i) % 3] = 1
            elif j < 3:
                coeff[3 + (i - 3 - j) % 3] = 1
            elif i == j == 6:
                coeff = [1, 1, 1, 0, 0, 0, 2]
            elif 6 in (i, j):
                coeff[3:6] = [1, 1, 1]
            else:
                coeff[(i - j) % 3] = 1
                coeff[3:6] = [a] * 3
                coeff[6] = 1
            row.append(coeff)
        tensor.append(row)
    return tensor


def exceptional_table_from_characters():
    """Apply the integral character-inversion formula in the generator corollary."""
    dimensions = ((1, 0), (1, 3), (1, 3), (2, 3), (2, 3), (3, 6), (8, 12))
    scalar = (1, 0, 0, 1, 1, 1, -1)
    dual = (0, 1, 2, 4, 3, 5, 6)

    def quadratic_product(x, y):
        a, b = x
        c, d = y
        return a*c + b*d, a*d + b*c + b*d

    def matrix_product(x, y):
        return tuple(sum(x[2*r + t] * y[2*t + s] for t in (0, 1))
                     for r, s in product(range(2), repeat=2))

    a_matrix = (0, 1, 1, 1)
    b_matrix = (0, -1, -1, 1)
    ab = matrix_product(a_matrix, b_matrix)
    ba = matrix_product(b_matrix, a_matrix)
    matrices = ((1, 0, 0, 1), a_matrix, b_matrix, ba, ab,
                matrix_product(ab, a_matrix), (0, 0, 0, 0))
    tensor = []
    for i in LABELS:
        row = []
        for j in LABELS:
            d_ij = quadratic_product(dimensions[i], dimensions[j])
            m_ij = matrix_product(matrices[i], matrices[j])
            coefficients = []
            for h in dual:
                a, b = quadratic_product(d_ij, dimensions[h])
                triple = matrix_product(m_ij, matrices[h])
                numerator = (18*a - 11*b + 12*scalar[i]*scalar[j]*scalar[h]
                             + 15*(triple[0] + triple[3]))
                coefficient, remainder = divmod(numerator, 60)
                assert remainder == 0 and coefficient >= 0
                coefficients.append(coefficient)
            row.append(coefficients)
        tensor.append(row)
    return tensor


def tables():
    output = []
    for a in (0, 1):
        tensor = integral_table(a)
        d = [1, 1, 1] + [2 + 2*a] * 3 + [3]
        assert sum(x*x for x in d) == (24, 60)[a]
        for i, j in product(LABELS, repeat=2):
            assert d[i]*d[j] == sum(x*y for x,y in zip(d,tensor[i][j]))
        output.append(dict(labels=['1', 'g', 'g^2', 'u0', 'u1', 'u2', 'z'],
                           dimensions=d, multiplication=tensor, dual=[0,2,1,3,4,5,6]))
    output.append(dict(labels=['1']+['X'+str(i) for i in range(1,7)],
                       dimensions=['1','1+3phi','1+3phi','2+3phi','2+3phi','3+6phi','8+12phi'],
                       multiplication=exceptional_table_from_characters(),
                       dual=[0,1,2,4,3,5,6]))
    for record, expected_max in zip(output, (2,2,19)):
        t, star = record['multiplication'], record['dual']
        assert max(n for row in t for cell in row for n in cell) == expected_max
        assert any(t[i][j] != t[j][i] for i,j in product(LABELS,repeat=2))
        for i,j,k in product(LABELS, repeat=3):
            assert t[i][j][k] >= 0 and t[i][j][k] == t[star[j]][star[i]][star[k]]
            assert t[i][j][0] == int(i==star[j])
            for h in LABELS:
                assert sum(t[i][j][m]*t[m][k][h] for m in LABELS) == sum(
                    t[j][k][m]*t[i][m][h] for m in LABELS)
    exceptional = output[2]['multiplication']
    assert exceptional == json.loads((HERE/'candidate.json').read_text())
    sigma = [0, 2, 1, 4, 3, 5, 6]
    for i, j, k in product(LABELS, repeat=3):
        assert exceptional[i][j][k] == exceptional[sigma[i]][sigma[j]][sigma[k]]
    generator1 = [[0, 1, 0, 0, 0, 0, 0],
                  [1, 1, 0, 0, 0, 0, 1],
                  [0, 0, 0, 0, 1, 0, 1],
                  [0, 0, 0, 0, 0, 1, 1],
                  [0, 0, 1, 0, 1, 0, 1],
                  [0, 0, 0, 1, 0, 1, 2],
                  [0, 1, 1, 1, 1, 2, 4]]
    generator2 = [[generator1[sigma[j]][sigma[k]] for k in LABELS] for j in LABELS]

    def left_action(matrix, coefficients):
        return [sum(coefficients[i] * matrix[i][k] for i in LABELS) for k in LABELS]

    def difference(first, *others):
        return [first[k] - sum(term[k] for term in others) for k in LABELS]

    for j in LABELS:
        unit = [int(j == k) for k in LABELS]
        x1, x2 = generator1[j], generator2[j]
        x6 = difference(left_action(generator1, x1), unit, x1)
        x4 = difference(left_action(generator1, x2), x6)
        x3 = difference(left_action(generator2, x1), x6)
        x5 = difference(left_action(generator1, x3), x6)
        assert [unit, x1, x2, x3, x4, x5, x6] == [exceptional[i][j] for i in LABELS]
    # Convert the principal graph's even indices to the ordered simple labels.
    from connection57 import P, star as graph_dual
    graph_labels = (0, 6, 1, 2, 5, 4, 3)
    for i, j in product(LABELS, repeat=2):
        u, v = graph_labels[i], graph_labels[j]
        right = len(set(P[i]).intersection(P[j]))
        left = len(set(P[graph_dual[i]]).intersection(P[graph_dual[j]]))
        assert right == int(i == j) + exceptional[u][1][v]
        assert left == int(i == j) + exceptional[1][u][v]
    return output


if __name__ == '__main__':
    from principal_graph_pair import check_isomorphism
    check_isomorphism()
    print("Unique rooted graph isomorphism: even duality is preserved and odd indices 2 and 5 are exchanged.")
    payload = tables()
    assert json.loads((HERE/'fusion_rings.json').read_text()) == payload
    print('All three multiplication tensors: associativity, duality, dimensions and maxima 2, 2, 19.')
