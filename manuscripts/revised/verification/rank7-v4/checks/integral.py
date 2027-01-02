"""Even commutative integral search in the rank-seven proof.

Adapted from S. Palcoux, rank 7, v3, arithmetic_certificate/small_integral.py,
functions reconstruct and identify. All unchanged steps are imported from
the archived source. This calculation does not read the rank-7 catalogue.
"""
from collections import Counter
from itertools import product

from common import HERE, dot, json
from small_integral import (I, profiles, splits, embeddings, admissible, second,
    systems, solve, can, subrings, fixed_lines, orbits, casimir, admissible_rows,
    labelled, ordered, joint_moments, details)

# The lower-rank input is the integral part of each established classification.
WINDOW = {1:{1}, 2:{2}, 3:{3,6}, 4:{4,10,12}, 5:{5,8,14,20,21,24,60},
          6:{6,12,18,24,36,60,72,168}}


LOWER = {tuple(sorted(d)) for d,N in json.loads((HERE/'lower.json').read_text()).values()}


def known(window, D, d, a):
    return (admissible(window,D,d,a)
            and (len(a) not in (5,6) or tuple(sorted(d[j] for j in a)) in LOWER))


def reconstruct(rank, window, module_diagnostics=None):
    """Reconstruct commutative candidates using only the preceding ranks."""
    I = range(rank)
    R = I[1:]
    count = Counter()
    raw = {}
    for p in profiles(k=rank, lo=2 if rank<7 else 3):
        D = p[-1]
        if (rank>=6 and D % 2) or any((D % f for f in p)):
            continue
        count['profiles'] += 1
        for b in splits(p):
            count['splits'] += 1
            for d, w in embeddings(D, b, rank-1):
                count['rows'] += 1
                if any(D % a for a in d):
                    continue
                count['frobenius'] += 1
                cols = list(zip(d, *w))
                if min(map(sum, cols)) < 0:
                    continue
                count['trace'] += 1
                if any((not known(window, D, d, [i for i in I if v[i] == v[0] * d[i]]) for v in w)):
                    continue
                count['kernels'] += 1
                opts = [(-1, 1) if cols.count(c) == 1 else (-1, 0, 1) for c in cols[1:]]
                if not second(b, w, opts):
                    continue
                count['indicators'] += 1
                for dual, op in systems(D, b, d, w):
                    count['duals'] += 1
                    for N in solve(d, b, w, dual, op):
                        count['tensors'] += 1
                        key = can(d, N)
                        if key in raw:
                            assert raw[key][0] == D and raw[key][3] == p
                        else:
                            raw[key] = (D, d, dual, p, N)
    count['classes'] = len(raw)
    out = {}
    for key, (D, d, dual, p, N) in raw.items():
        if module_diagnostics is not None:
            from modules import audit
            audit(d,dual,N,module_diagnostics)
        if any((not known(window, D, d, a) for a in subrings(N, dual))):
            continue
        count['subrings'] += 1
        h = dict(fixed_lines(d, N))
        opts = [(0,) if dual[i] != i else (1,) if i in h else (-1, 1) for i in R]
        b, w = zip(*orbits(p, casimir(N), N, d))
        if not second(b, w, opts):
            continue
        count['fixed'] += 1
        if next(admissible_rows(D, d, b, w, h), None) is not None:
            out[key] = (D, d, dual, p, N)
    count['final'] = len(out)
    print("Even commutative, rank" if rank >= 6 else "Commutative, rank", rank, dict(count))
    assert count == {'profiles':7924,'splits':18078,'rows':25121,
                     'frobenius':6934,'trace':3370,'kernels':1733,
                     'indicators':1581,'duals':668,'tensors':394,'classes':86,
                     'subrings':86,'fixed':75,'final':38}
    return out


def identify(candidates):
    """Match to constructed models directly. No census or catalogue file is read."""
    models = labelled()
    count = [0,0,0]
    matched, excluded = {}, {}
    # The following labels are for cross-reference only. The exclusions are
    # tested on the reconstructed tables, using dimension and duality.
    names = {(96,7):37, (112,7):43, (112,5):44, (136,7):51,
             (156,5):56, (160,7):58, (160,5):59}
    for key, table in candidates.items():
        if not joint_moments(table,count):
            continue
        D,d,dual,p,N = ordered(table)
        selfdual = sum(j == dual[j] for j in I)
        assert key == can(d,N)
        possibilities = [i for i,M in models.items() if
                         all(dot(M[j][k],d) == d[j]*d[k] for j,k in product(I,repeat=2))
                         and key == can(d,M)]
        if possibilities:
            i, = possibilities
            assert i not in matched
            matched[i] = D
            if i == 93:
                assert not list(subrings(N,dual))
        else:
            pair = (D,selfdual)
            assert pair not in excluded
            excluded[pair] = (D,d,dual,p,N)
            assert pair in names
    print("Models of even commutative candidates", sorted(matched))
    print("Remaining pairs (dimension, self-dual count)", sorted(excluded))
    print("S forms, triples, triples after the joint inequalities",count)
    assert count == [92,1145,91]
    assert sorted(matched) == [3,5,7,9,12,21,22,24,27,49,93]
    assert set(excluded) == set(names)
    details({names[t]:excluded[t] for t in names})


def verify():
    from modules import report
    counts=Counter()
    identify(reconstruct(7, WINDOW, counts))
    report(counts)


if __name__ == '__main__':
    verify()
