"""Sign families for the last lists at dyadic valuation seven."""
from collections import Counter
from importlib import import_module

import octmultisplit
import octmultiproper
import octmultiexception
import octmultifourmodes
import octmultifourmesh
import octmultifourgroups
import octmultifourfinish


# Each name denotes the function records in the module with prefix octmulti.
LISTS = """
matchangle matchgram matchmix
partial adjoint balance coordtest scalar exception
disjoint disjointangle flat difference fixedphase pairedshift phaseangle
phaseorbits phasesplit halfsigns integralpair halfrow
pairsieve pairorbit pairrows pairtags pairsmall pairregular pairsaturate
pairwhole pairnine pairmixed pairjoint pairpeak pairbalanced pairtransport
pairisolate pairfive pairtwoshift pairtworanks pairtrace pairhigh
pairfinaleight pairglobal
solitary threehalf threegram threefinish losspair lossangle losstags lossclose
lossadj lossq sevenrows
fourmodes fourparity fourpure fourjoint fouravoid fourgroups fourfinish
fourmesh quarterloss quarterframe quarterthird quarterlarge
sevencontact sevenlead sevenshift sevenbits sevenpeak sevenlow sevenhigh
sevenpieces sevenlastx sevenforty sevenloss sevenend
""".split()


def sources():
    for name in LISTS:
        yield name, import_module("octmulti" + name).records()
    ordinary, special = octmultiexception.branches()
    yield "ordinary", ordinary
    yield "special", special
    yield "other", octmultifourmodes.other()
    yield "quarters", octmultifourmesh.quarters()
    yield "groupscombined", octmultifourgroups.combined()
    yield "finishcombined", octmultifourfinish.combined()


def rows(path):
    data = path.read_bytes()
    assert len(data) % 14 == 0
    for i in range(0, len(data), 14):
        yield data[i:i+14]


# Bit positions refer to X and then Y at 12,60,8,40,24,120.
TESTS = [(1, 3, 5), (1, 4), (3, 4, 5), (9, 10, 11), (7, 10)]
PARITIES = [sum(1 << j for j in t) for t in TESTS]


def families(catalog, source, flags, shapes):
    projections = [tuple(map(int, r.split())) for r in catalog.read_text().splitlines()]
    flags, shapes = flags.read_bytes(), shapes.read_bytes()
    assert len(flags) == 1596662 and len(shapes) == 2*len(flags)
    ids, which, signs, labels = {}, {}, [], []
    absolute = bytes(abs(i - 32) for i in range(256))
    for i, row in enumerate(rows(source)):
        pos = int.from_bytes(row[:2], "little")
        assert 1 <= pos <= len(projections) and max(row[2:]) <= 64
        p = projections[pos-1]
        assert (p[13], p[14]) == (2048*(row[4]-32), 2048*(row[10]-32))
        key = row[:2] + row[2:].translate(absolute)
        k = ids.setdefault(key, len(ids))
        if k == len(signs):
            signs.append(set())
            labels.append((flags[i], shapes[2*i:2*i+2]))
        assert labels[k] == (flags[i], shapes[2*i:2*i+2])
        assert row not in which
        which[row] = k
        s = sum(1 << j for j, v in enumerate(row[2:]) if v < 32 and j % 6 != 2)
        assert s not in signs[k]
        signs[k].add(s)
    assert len(which) == len(flags)
    counts = Counter()
    weights = Counter()
    for key, k in ids.items():
        t = signs[k]
        support = sum(1 << j for j, v in enumerate(key[2:]) if v and j % 6 != 2)
        # A constant parity on the observed signs gives an affine equation.
        base = next(iter(t))
        equations = tuple(i for i, a in enumerate(PARITIES)
                          if a & support == a and
                          all(((s ^ base) & a).bit_count() % 2 == 0 for s in t))
        assert len(equations) <= 2  # any two masks are distinct and nonzero
        assert len(t) == 2 ** (support.bit_count() - len(equations))
        counts[equations] += 1
        weights[len(equations)] += len(t)
    assert counts == {(): 52275, (0,): 1632, (1,): 320, (2,): 66, (3,): 48,
                      (0, 4): 160, (1, 4): 16}, counts
    assert weights == {0: 1564550, 1: 29968, 2: 2144}
    return which, [len(t) for t in signs]


def changes(which, sizes, inputs):
    cuts = {}
    for name, path in inputs:
        assert name not in cuts
        seen, count, opposite = set(), Counter(), Counter()
        for row in rows(path):
            assert row not in seen
            seen.add(row)
            k = which[row]
            count[k] += 1
            if (row[6]-32)*(row[12]-32) < 0:
                opposite[k] += 1
        part = set()
        for k, n in count.items():
            if n == sizes[k]:
                continue
            assert 2*n == sizes[k] and opposite[k] == n
            part.add(k)
        cuts[name] = part
    assert len(cuts) == 84
    assert {name for name, t in cuts.items() if t} == {"pairrows", "pairtags", "pairsmall"}
    t = cuts["pairtags"]
    assert len(cuts["pairrows"]) == 2 and cuts["pairrows"] < t
    assert t == cuts["pairsmall"] and len(t) == 52
    assert sum(sizes[k] for k in t) == 1500
    assert len({row[:2] for row, k in which.items() if k in t}) == 8
    signs = Counter()
    for row, k in which.items():
        if k in t:
            assert abs(row[6]-32) == abs(row[12]-32) == 16
            if (row[6]-32)*(row[12]-32) < 0:
                signs[k] += 1
    assert all(signs[k]*2 == sizes[k] for k in t)


def run():
    if not __debug__:
        raise SystemExit("Assertions are required")
    ids, sizes = families(octmultisplit.projection(), octmultiproper.records(),
                          octmultiproper.supports(), octmultiproper.shapes())
    changes(ids, sizes, sources())
    print("Conductor 120. The 1596662 lifts form 54517 sign families, of which 52 split in the later lists.")


if __name__ == "__main__":
    run()
