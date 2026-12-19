"""The missing symmetric triple coefficients in the two centralizers.

W triples are stored on unordered triples with the duality imposed.
Supply no fusion tables. Select the orbits one at a time and debit
the remaining pair sums with the corresponding incidence numbers.
"""

from collections import Counter
from itertools import combinations_with_replacement as multisets
from itertools import permutations, product


def tensors(star, actions):
    w = range(len(star))

    def orbit(t):
        return min(tuple(sorted(t)), tuple(sorted(star[k] for k in t)))

    def incidence(t):
        support = set(permutations(t)) | set(permutations(tuple(star[j] for j in t)))
        return Counter((i, j) for i, j, k in support if i <= j)

    left = {(i, j): 3 - len(actions) + sum(a[star[i]] == j for a in actions)
            for i, j in multisets(w, 2)}
    counts = {t: incidence(t) for t in multisets(w, 3) if t == orbit(t)}
    tval = {}

    def fill():
        if len(tval) == len(counts):
            if not any(left.values()):
                yield {t: tval[orbit(t)] for t in product(w, repeat=3)}
            return
        avail = {p: [] for p in left}
        for t, incidences in counts.items():
            if t not in tval:
                for p in incidences:
                    avail[p].append(t)
        if any(not a and left[p] for p, a in avail.items()):
            return
        p = min((p for p in left if avail[p]), key=lambda q: (left[q], len(avail[q])))
        t = avail[p][0]
        occ = counts[t]
        for v in range(1 + min(left[q] // occ[q] for q in occ)):
            tval[t] = v
            for q in occ:
                left[q] -= v * occ[q]
            yield from fill()
            for q in occ:
                left[q] += v * occ[q]
            del tval[t]

    yield from fill()


def canonical(table, star, actions):
    w = range(len(star))

    def commutes(p):
        return all(a[p[i]] == p[a[i]] for i in w for a in actions + (star,))

    return min(''.join(str(table[p[i], p[j], p[k]]) for i, j, k in multisets(w, 3))
               for p in permutations(w) if commutes(p))


def classify(star, actions):
    w = range(len(star))

    def pairing(i, j, k, l):
        # Suppress the constant contribution of the C labels.
        return (sum((a[star[i]] == j) == (a[star[k]] == l) for a in actions)
                + sum(table[i, j, h] * table[k, l, star[h]] for h in w))

    got = set()
    count = survivors = 0
    for table in tensors(star, actions):
        count += 1
        if any(table[i, j, k] != table[a[i], a[j], k]
               for a in actions for i, j, k in product(w, repeat=3)):
            continue
        if all(pairing(i, j, k, l) == pairing(i, k, j, l)
               for i, j, k, l in product(w, repeat=4)):
            survivors += 1
            got.add(canonical(table, star, actions))
    print("W", star, actions[-1], "pair sums", count,
          "symmetric pairings", survivors, sorted(got))
    return got


def order_nine(p, q):
    # H = Z/p x Z/q. Take one representative of each nonzero sign pair.
    def sign(x, y):
        return min((x % p, y % q), (-x % p, -y % q))

    reps = sorted({sign(i, j) for i in range(p) for j in range(q)} - {(0, 0)})
    table = {}
    for i, j, k in product(range(4), repeat=3):
        a, b = reps[i]
        c, d = reps[j]
        table[i, j, k] = int(reps[k] not in {sign(a+c, b+d), sign(a-c, b-d)})
    identity = tuple(range(4))
    result = canonical(table, identity, (identity,))
    print("order nine", (p, q), result)
    return result


def run():
    e, s = (0, 1, 2), (0, 2, 1)
    for star, act in product((e, s), repeat=2):
        got = classify(star, (e, act))
        expected = set() if act == e else {"1110001111"}
        if act == s and star == e:
            expected.add("1110000202")
        assert got == expected
    e = tuple(range(4))
    expected = {order_nine(1, 9), order_nine(3, 3)}
    assert len(expected) == 2
    for star in (e, (1, 0, 2, 3), (1, 0, 3, 2)):
        assert classify(star, (e,)) == (expected if star == e else set())


if __name__ == "__main__":
    run()
