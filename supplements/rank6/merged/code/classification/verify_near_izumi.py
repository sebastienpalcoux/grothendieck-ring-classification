"""Exact dimension of the linear Izumi equations at C5+40. Standard library only."""
from collections import deque
from fractions import Fraction
from itertools import product


def sign_phase(index):
    return 3 * (index % 2)


def c_phase(index):
    return 1 if index < 4 else 5


def relations(key, eigenphase):
    r, s, t, u = key
    # Each row gives target, sixth-root exponent and conjugation flag.
    yield (s, t ^ 1, r ^ 1, u), eigenphase - 3 - sign_phase(r) - sign_phase(t) - c_phase(u), 0
    yield (t ^ 1, u ^ 1, r ^ 1, s ^ 1), sum(map(sign_phase,key)) + c_phase(r) - c_phase(t), 0
    yield (t, s ^ 1, r, u ^ 1), sign_phase(s) + sign_phase(u), 1


def real_generators(eigenphase):
    seen = set()
    for start in product(range(8), repeat=4):
        if start in seen:
            continue
        values = {start:(0,0)}
        queue = deque([start])
        allowed_line = None
        forced_zero = False
        while queue:
            key = queue.pop()
            exp, conjugate = values[key]
            for target, scalar, flip in relations(key,eigenphase):
                propagated = (scalar + (-1)**flip * exp) % 6
                parity = conjugate ^ flip
                if target not in values:
                    values[target] = propagated, parity
                    queue.append(target)
                    continue
                old, old_parity = values[target]
                if parity == old_parity:
                    if old != propagated:
                        forced_zero = True
                else:
                    phase = ((propagated-old) * (-1)**old_parity) % 6
                    if allowed_line is not None and phase != allowed_line:
                        forced_zero = True
                    allowed_line = phase
        seen.update(values)
        if not forced_zero:
            # z = zeta_6^phase conjugate(z) has z on the zeta_12^phase line.
            for direction in ([0,3] if allowed_line is None else [allowed_line]):
                yield {key:(2*phase + (-1)**flip * direction) % 12
                       for key,(phase,flip) in values.items()}


# Sparse exact linear algebra over Q(sqrt(3)); each coefficient is a pair.
zero = (0,0)
one = (1,0)
cosine = [(2,0),(0,1),(1,0),zero,(-1,0),(0,-1),(-2,0),(0,-1),(-1,0),zero,(1,0),(0,1)]


def mul(x,y):
    a,b = x
    c,d = y
    return a*c+3*b*d, a*d+b*c


def inv(x):
    a,b = x
    norm = a*a-3*b*b
    return Fraction(a,norm), Fraction(-b,norm)


def accumulate(column,row,x):
    a,b = column.get(row,zero)
    result = a+x[0], b+x[1]
    if result == zero:
        column.pop(row,None)
    else:
        column[row] = result


def trace_equations(values):
    column = {}
    for (r,s,t,u),phase in values.items():
        rows = []
        if r == t:
            rows.append(16*s+2*u)
        if s == u:
            rows.append(128+16*r+2*t)
        for row in rows:
            accumulate(column,row,cosine[phase])
            accumulate(column,row+1,cosine[(3-phase)%12])
    return column


def insert(column,basis):
    while column:
        row = min(column)
        if row not in basis:
            factor = inv(column[row])
            basis[row] = {r:mul(factor,x) for r,x in column.items()}
            return
        a,b = column[row]
        for r,x in basis[row].items():
            accumulate(column,r,mul((-a,-b),x))


basis = {}
counts = []
for e in (1,3,5):
    count = 0
    for values in real_generators(e):
        count += 1
        insert(trace_equations(values),basis)
    counts.append(count)
assert counts == [368,336,368]
assert len(basis) == 28
right = {row:one for i in range(8) for row in (18*i,128+18*i)}
insert(right,basis)
assert len(basis) == 28
print('Linear phases:', counts, 'partial-trace rank:',len(basis),
      'real affine dimension:',2*counts[0]+counts[1]+2*counts[2]-len(basis))
