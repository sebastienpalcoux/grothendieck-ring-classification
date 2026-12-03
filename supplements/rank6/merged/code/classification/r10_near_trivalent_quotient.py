"""Certify the degree-three corner dimensions in the charged trivalent reversal."""
from itertools import product
from math import isqrt

PRIME = 1801
assert all(PRIME % d for d in range(2, isqrt(PRIME) + 1))
q = 350
omega = 1727
assert pow(q, 5, PRIME) == pow(omega, 3, PRIME) == 1 and q != 1 and omega != 1
phases = (omega, pow(omega, 2, PRIME))
sqrt5 = (q + q**4 - q**2 - q**3) % PRIME
phi = (-q**2 - q**3) % PRIME
assert sqrt5**2 % PRIME == 5 and (phi**2 - phi - 1) % PRIME == 0


def fourier(i, j, sign):
    return -pow(q, (sign * (2*i*i - i*j)) % 5, PRIME) * pow(sqrt5, -1, PRIME) % PRIME


def atom(i, source, target):
    if i % 5 == 0:
        return () if source == target else None
    return ((i % 5, target),)


def compose(left, right):
    return None if left is None or right is None else left + right


def add(row, word, coefficient):
    if word is not None:
        value = (row.get(word, 0) + coefficient) % PRIME
        if value:
            row[word] = value
        else:
            row.pop(word, None)


def quadratic_relations(source, target):
    def forward(i, j):
        return fourier(j, -i, -1)

    def backward(i, j):
        return fourier(i, -j, 1)

    rows = []
    for i, j in product(range(5), repeat=2):
        row = {}
        add(row, () if i == j and source == target else None, 2 - phi)
        add(row, atom(i, source, target),
            -(phi-1) * forward(i, j) * phases[target]**2)
        add(row, atom(-j, source, target),
            -(phi-1) * backward(i, j) * phases[source])
        for k, middle in product(range(5), range(2)):
            add(row, compose(atom(i, source, middle), atom(k, middle, target)),
                forward(i, k) * forward(k, j) * phases[middle]**2 * phases[target]**2)
            add(row, compose(atom(-k, source, middle), atom(-j, middle, target)),
                backward(i, k) * backward(k, j) * phases[source] * phases[middle])
        rows.append(row)
    for i in range(1, 5):
        row = {}
        add(row, () if source == target else None, -1)
        for middle in range(2):
            add(row, compose(atom(i, source, middle), atom(-i, middle, target)), 1)
        rows.append(row)
    return rows


def reduce_rows(rows, degree, source, target):
    words = [()] if source == target else []
    for k in range(1, degree + 1):
        words.extend(tuple(zip(letters, middle + (target,)))
                     for letters in product(range(1, 5), repeat=k)
                     for middle in product(range(2), repeat=k-1))
    index = {word: j for j, word in enumerate(words)}
    pivots = {}
    for relation in rows:
        row = {index[word]: value for word, value in relation.items()}
        while row:
            key = max(row)
            value = row[key]
            if key not in pivots:
                inv = pow(value, -1, PRIME)
                pivots[key] = {j: inv*c % PRIME for j, c in row.items()}
                break
            for j, coefficient in pivots[key].items():
                add(row, j, -value * coefficient)
    basis = [{words[j]: c for j, c in row.items()} for _, row in sorted(pivots.items())]
    return basis, len(words) - len(basis)


def verify():
    corners = list(product(range(2), repeat=2))
    first = {}
    for s, t in corners:
        first[s, t], dim = reduce_rows(quadratic_relations(s, t), 2, s, t)
        assert len(first[s, t]) == 28 and dim == 8 + (s == t)
    for s, t in corners:
        relations = list(first[s, t])
        for j, k in product(range(2), range(1, 5)):
            relations.extend({((k,j),)+w: c for w, c in row.items()} for row in first[j, t])
            relations.extend({w+((k,t),): c for w, c in row.items()} for row in first[s, j])
        basis, dim = reduce_rows(relations, 3, s, t)
        assert dim == 2 * (s == t)
        print(f'corner ({s},{t}), rank {len(basis)}, quotient dimension bound {dim}')


if __name__ == '__main__':
    verify()
