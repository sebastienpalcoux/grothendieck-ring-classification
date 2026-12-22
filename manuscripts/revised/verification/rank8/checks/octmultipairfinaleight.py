"""Extract the last profile at (2,3) after the eight-position exclusion."""
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import octmultipairhigh
import octmultisplit


def separate(catalog, source):
    rows = [tuple(map(int, x.split())) for x in Path(catalog).read_text().splitlines()]
    source = Path(source).read_bytes()
    assert len(source) == 144 * 14
    kept = []
    for j in range(0, len(source), 14):
        a = source[j:j + 14]
        p = rows[a[0] + 256 * a[1] - 1][3:20]
        k = tuple(p[t] for t in (12, 13, 8, 9))
        if k == (8*2048, 8*2048, -14*2048, 32*2048):
            kept.append(a)
    assert len(kept) == len(set(kept)) == 108
    positions = [a[0] + 256*a[1] for a in kept]
    assert positions.count(7638) == 48 and positions.count(12804) == 60
    a, b = rows[7637], rows[12803]
    assert a[0] != b[0] and a[20:] != b[20:]
    # Both projections have the same 17 numerical coordinates. Compare the
    # actual signed records with the two products of sets in the proof.
    common = (0, 0, 0, 16, 16, 0, 0, 0, -14, 32, 0, 0, 8, 8, 0, 0, 0)
    assert tuple(a[3:20]) == tuple(b[3:20]) == tuple(v * 2048 for v in common)
    lifts = set()
    for index in (7638, 12804):
        pairs = [(i, j) for i in (-2, 2) for j in (-2, 2)]
        if index == 12804:
            pairs.append((0, 0))
        for x12 in (-2, 0, 2):
            for x60 in (-3, -1, 1, 3):
                for x40, x120 in pairs:
                    coords = (x12, x60, 0, x40, 0, x120) + (0,) * 6
                    lifts.add(index.to_bytes(2, 'little') + bytes(32 + 8*v for v in coords))
    assert lifts == set(kept)
    return b"".join(kept)


@lru_cache(maxsize=1)
def _data():
    if not __debug__:
        raise SystemExit("Assertions required")
    folder = TemporaryDirectory()
    records = Path(folder.name)/"remaining.bin"
    flags = records.with_suffix(".mask")
    records.write_bytes(separate(octmultisplit.projection(), octmultipairhigh.records()))
    flags.write_bytes(bytes([64])*108)
    return folder, records, flags


def records(j=0):
    assert j == 0
    return _data()[1]


def supports(j=0):
    assert j == 0
    return _data()[2]


def run():
    from octmultipairlists import count
    import octmultisplit, octmultipairtrace
    assert count(octmultisplit.projection(), octmultipairtrace.records(),
                 records(), None, None) == (336, 5, 5, 5)
    records()
    print("Conductor 120. The last profile at (2,3) comprises 108 lifts.")


if __name__ == "__main__":
    run()
