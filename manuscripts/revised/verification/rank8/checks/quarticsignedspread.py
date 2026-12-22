"""Separating inequalities for the signed complement at s < t.

Use --find to search numerically for multipliers. The ordinary run
verifies the integer certificates with no numerical dependencies.
"""
import json
import sys
from itertools import combinations_with_replacement
from pathlib import Path
import quarticsignedequalnorm as m
from quarticsignedequalnorm import B, D, add, mul, sub, s, t, Q, q, r, p, e, le

DATA = Path(__file__).with_suffix('.json')


def cuts(ds, active=None):
    c = m.Cuts(ds, active)
    c.rows[0] = le(sub(s, t), 100)
    c.rows[1] = le(mul(-4, t), -B + 100)
    for i in range(1, 20):
        # s² - s + 2b(1-t) - b²(Q+3-4t) <= 0 with b = i/20.
        c.forms.append((((400, s),),
                        add(mul(400*B, s), mul(-40*B*i, sub(e, t)),
                            mul(B*i*i, add(Q, mul(3, e), mul(-4, t))),
                            mul(10**6, e))))
    return c

# Lower bounds for q in multiples of 10^-5, upper for p in 10^-2.
# An integer key denotes a second small reciprocal in a single orbit.
# A pair key gives the two quadratic modes in the separate case.
BOUNDS = {
    ((8, 16, 16), 0): ((2520, 4320, 4320), (12, 12, 12)),
    ((8, 16, 16), 1): ((17550, 17550, 17550), (12, 12, 12)),
    ((5, 8, 40), 0): ((12600, 360, 8100), (22, 22, 27)),
    ((5, 8, 40), 1): ((360, 8100, 4320), (22, 17, 22)),
    ((5, 8, 40), 2): ((8100, 12600, 17550), (12, 12, 12)),
    ((5, 12, 60), 0): ((12600, 2520, 12600), (17, 17, 17)),
    ((5, 13, 65), 0): ((12600, 12600, 17550), (17, 17, 12)),
    ((5, 20, 20), 0): ((12600, 900, 900), (17, 17, 17)),
    ((5, 20, 20), 1): ((12600, 12600, 12600), (12, 12, 12)),
    ((5, 15, 15), 0): ((12600, 8100, 8100), (27, 27, 27)),
    ((5, 8, 40), (0, 0)): ((9000, 450, 9000), (21, 21, 26)),
    ((5, 8, 40), (0, 1)): ((450, 450, 900), (26, 21, 26)),
    ((5, 8, 40), (0, 2)): ((9000, 450, 9000), (21, 21, 21)),
    ((5, 8, 40), (1, 1)): ((450, 9000, 4500), (21, 16, 21)),
    ((5, 8, 40), (1, 2)): ((450, 9000, 9000), (21, 16, 21)),
    ((5, 8, 40), (2, 2)): ((9000, 9000, 18000), (11, 11, 11)),
    ((5, 12, 60), (0, 0)): ((9000, 2700, 9000), (16, 16, 16)),
    ((5, 12, 60), (0, 1)): ((2700, 9000, 9000), (11, 11, 16)),
    ((5, 13, 65), (0, 0)): ((9000, 9000, 18000), (16, 16, 11)),
    ((5, 13, 65), (0, 1)): ((9000, 18000, 18000), (11, 16, 11)),
    ((5, 20, 20), (0, 0)): ((9000, 900, 900), (16, 16, 16)),
}


def run(find=False):
    if find:
        from quarticsignedequalnorm_find import Oracle
    data = [] if find else json.loads(DATA.read_text())
    size = [0, 0, 0, 0]
    seen = set()
    for ds in m.fields():
        cyclic = ds[1] == ds[2]
        for key in [*range(2 if cyclic else 3),
                    *combinations_with_replacement(range(1 if cyclic else 3), 2)]:
            single = isinstance(key, int)
            c = cuts(ds, None if single else key)
            if find:
                oracle = Oracle(c)
            extra = [le(r[key], B//100000)] if single else []
            def prove(rows=(), A=()):
                eq = extra + list(rows)
                if find:
                    data.append(oracle.certificate(eq, (), A))
                w = data[size[0]]
                assert w and m.verify(c, w, eq, (), A), (ds, key, rows, A)
                size[0] += 1
            size[1] += 1
            if (ds, key) not in BOUNDS:
                prove()
                continue
            seen.add((ds, key))
            L, U = BOUNDS[ds, key]
            for i in range(3):
                prove([le(q[i], L[i]*B//100000)])
                prove([le(mul(-1, p[i]), -U[i]*B//100)])
            for A in m.alphas(ds, L, U):
                size[2 if single else 3] += 1
                prove(A=A)
            if find:
                print(ds, key, size, flush=True)
    assert set(BOUNDS) == seen and len(data) == size[0]
    if find:
        DATA.write_text(json.dumps(data, separators=(',', ':'))+'\n')
    print('Large complementary lengths below the signed mass, certificates, cases, two alpha counts', *size)


if __name__ == '__main__':
    run('--find' in sys.argv)
