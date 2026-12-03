"""Multiply every half-E6 pentagon and unitarity identity over the exact number field.

The matrix entries and radical-field routines are built by the companion
r9_verify_half_realization.py. This replay works directly in characteristic
zero, with rational arithmetic throughout and without modular specialization.
"""
import r9_verify_half_realization as h


def apply(matrix, vector):
    """Act on a sparse column of exact complex radical expressions."""
    output = {}
    for i, row in enumerate(matrix):
        entry = h.zero
        for j, coefficient in vector.items():
            factor = row[j]
            if factor == h.zero:
                continue
            if factor == h.one:
                term = coefficient
            elif coefficient == h.one:
                term = factor
            else:
                term = h.cmul(factor, coefficient)
            entry = term if entry == h.zero else h.cplus(entry, term)
        if entry != h.zero:
            output[i] = entry
    return output


def adjoint(matrix):
    return [[h.conj(entry) for entry in column] for column in zip(*matrix)]


def compose(matrices, vector):
    for matrix in reversed(matrices):
        vector = apply(matrix, vector)
    return vector


def check_neutral(label):
    b = h.B[label]
    n = len(b)
    off = int(label == 0)
    d, c = h.zmat(n), h.zmat(n)
    if off:
        d[0][0] = c[0][0] = h.one
    basis = h.two(label)
    for i, (x, y, g) in enumerate(basis):
        d[i+off][i+off] = h.roots[28] if y == 2 else h.one
        j = basis.index((y,x,g))
        c[j+off][i+off] = h.cbraid(x,y,h.g(h.labs[label],g))
    star = adjoint(b)
    for j in range(n):
        column = {j:h.one}
        assert compose((b,d,b),column) == compose((d,c,d),column)
        assert compose((b,star),column) == column


def main():
    for label in h.jset:
        check_neutral(label)
    print("Verified all six neutral pentagon and unitarity blocks.", flush=True)
    for label in (2,3,4,9):
        left, right, change, braid = h.ms[label]
        reverse = adjoint(change)
        transported = (reverse, right, change)
        for j in range(len(left)):
            column = {j:h.one}
            assert compose((change,reverse),column) == column
            assert compose((left,*transported,left),column) == compose((*transported,braid,*transported),column)
        print(f"Verified all {len(left)} columns of exterior block {label} and its unitary channel change.", flush=True)
    print("All identities hold directly in characteristic zero.")


if __name__ == "__main__":
    main()
