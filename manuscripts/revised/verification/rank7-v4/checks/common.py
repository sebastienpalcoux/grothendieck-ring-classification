"""Exact shared operations for the rank-seven revision.

Run with ordinary CPython and assertions enabled. The production archive
keeps the author's published data and subroutines in baseline/.
"""
import json
import sys
from fractions import Fraction as Q
from itertools import permutations, product, combinations_with_replacement as cwr
from math import prod
from pathlib import Path

if not __debug__:
    raise RuntimeError('Run with assertions enabled')
HERE = Path(__file__).resolve().parent
BASE = HERE.parent / 'baseline'
sys.path.insert(0, str(BASE / 'arithmetic_certificate'))
from q_five_frames import dot, bezout, symbols


def plane(s, a, v, t, i, j, k):
    """Trace of r_i r_j r_k / f for r = a + alpha v, t = Tr(alpha)."""
    mix = a[i]*v[j]*v[k] + a[j]*v[i]*v[k] + a[k]*v[i]*v[j]
    return s*a[i]*a[j]*a[k] + Q(mix + t*v[i]*v[j]*v[k], dot(v, v))


def static(sp, frame, i, j, k):
    """Contribution of all ordinary static rows to a triple."""
    total = Q(0)
    for (f, d), block in zip(sp, frame, strict=True):
        x = block[0]
        a = x[i]*x[j]*x[k]
        if not d:
            total += Q(a, f)
        else:
            y = block[1]
            b = x[i]*y[j]*y[k] + y[i]*x[j]*y[k] + y[i]*y[j]*x[k]
            total += Q(2*(a+d*b), f*x[0]**3)
    return total


def triples(sp, frame, s, a, v, t, other=None):
    """Return symmetric triple coefficients or None.

    t=None is the family case. Then return the constant term, requiring
    integrality modulo one common free parameter and nonnegativity of
    every coefficient that is independent of that parameter.
    """
    z = {}
    for ix in cwr(range(1, 7), 3):
        val = static(sp, frame, *ix) + plane(s, a, v, t or Q(0), *ix)
        if other is not None:
            val += plane(*other, *ix)
        if t is not None or not all(v[i] for i in ix):
            if val % 1 or val < 0:
                return
        z[ix] = val
    if t is None:
        w = bezout(v)
        theta = -sum(z[tuple(sorted(ix))]*prod(w[i] for i in ix)
                     for ix in product(range(1, 7), repeat=3)) % 1
        if any((x+theta*prod(v[i] for i in ix)) % 1 for ix, x in z.items()):
            return
    return z


def indicators(du, frame, sp, h, v, z, *, family=False):
    """Only force a positive indicator where the relevant parity is known."""
    for nu in symbols(du, frame, sp):
        assert all(e == 1 for e in du[1])
        for i in range(1, 7):
            if nu[i] >= 0:
                continue
            if not v[i] and h[i] == 1:   # an involution fixes a simple in odd rank
                break
            if any((not family or not v[i] or not v[l]) and
                   z[tuple(sorted((i, l, du[0][l])))] % 2 for l in range(1, 7)):
                break
        else:
            yield nu


def tensor(z, du):
    """Convert symmetric unit multiplicities to the ordered fusion tensor."""
    def entry(i, j, k):
        if not i:
            return int(j == k)
        if not j:
            return int(i == k)
        if not k:
            return int(i == du[j])
        return z[tuple(sorted((i, j, du[k])))]
    return [[[entry(i, j, k) for k in range(7)]
             for j in range(7)] for i in range(7)]


def match(name, z, du):
    """Check every entry, including products with 1 and the duality column."""
    given = json.loads((BASE / 'realized_rings.json').read_text(encoding='utf-8'))
    goal, = [r['N'] for r in given['rings'] if r['id'] == name]
    x = tensor(z, du)
    for p0 in permutations(range(1, 7)):
        p = (0,) + p0
        if all(x[i][j][k] == goal[p[i]][p[j]][p[k]]
               for i, j, k in product(range(7), repeat=3)):
            return p
    raise AssertionError(f'Tensor does not agree with {name}')
