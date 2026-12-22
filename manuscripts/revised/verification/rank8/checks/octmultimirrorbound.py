"""Angular certificates on common supports at valuation seven."""
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import octmultimirror
import octmultisplit
from octmultifivepairbound import check_line


def profile(prefix):
    """The seventeen angular parameters on the scale 256."""
    z = prefix[3:20]
    assert len(z) == 17 and not any(z[j] for j in (0, 1, 2, 7))
    assert all(a % 256 == 0 for a in z)
    z = [a // 256 for a in z]
    r, v, x, y = z[8:12]
    assert v % 2 == 0
    out = [(256 + v) // 2]
    for t in (12, 13, 3, 5, 4, 6):
        out.extend([256-z[t], z[t]])
    return tuple(out + [y, v, x, r])


def bounds():
    data = Path(__file__).with_suffix('.txt').read_text().splitlines()
    result = defaultdict(int)
    for row in data:
        cert = list(map(int, row.split()))
        check_line(cert)
        result[tuple(cert[1:18])] |= cert[0] % 256
    assert len(data) == 173
    return result


def project(catalog, records, flags, dst, out):
    if not __debug__:
        raise SystemExit("Assertions are required")
    masks = bounds()
    src = records.read_bytes()
    bits = flags.read_bytes()
    assert len(src) == 14*len(bits) == 14*3256231
    lines = [list(map(int, row.split())) for row in catalog.read_text().splitlines()]
    assert len(lines) == 15159
    seen = set()
    stats = Counter()
    allowed = {}
    keep = bytearray()
    left = bytearray()
    for j, flag in enumerate(bits):
        pos = 14*j
        i = src[pos] + 256*src[pos+1]
        assert 1 <= i <= len(lines)
        if flag > 1:
            if i not in allowed:
                pr = profile(lines[i-1])
                code = tuple(j for j in range(2, 6) if pr[2*j+2])
                assert len(code) == 2
                allowed[i] = (code, masks.get(pr, 0))
            code, mask = allowed[i]
            assert flag & ~1 in (2, 16, 32)
            flag &= ~mask
            stats[code, flag] += 1
            if not flag:
                continue
        keep.extend(src[pos:pos+14])
        left.append(flag)
        seen.add(i)
    counts = tuple((sum(stats[c, f] for f in range(34)), stats[c, 0], stats[c, 1])
                   for c in sorted({k for k, f in stats}))
    report = (counts, len(seen), len({lines[i-1][0] for i in seen}),
              len({tuple(lines[i-1][20:]) for i in seen}), len(left),
              sum(f > 1 for f in left))
    assert report == (((16856, 16856, 0), (382488, 220704, 156276),
                       (114096, 90240, 0), (7608, 7608, 0)),
                      13459, 758, 997, 2920823, 29364), report
    assert len(keep) == 14*len(left)
    dst.write_bytes(keep)
    out.write_bytes(left)
    return report


@lru_cache(maxsize=1)
def _data():
    folder = TemporaryDirectory()
    dst = Path(folder.name) / "signed.bin"
    flags = Path(folder.name) / "supports.bin"
    project(octmultisplit.projection(), octmultimirror.records(),
            octmultimirror.supports(), dst, flags)
    return folder, dst, flags


def records(j=0):
    assert j == 0
    return _data()[1]


def supports(j=0):
    assert j == 0
    return _data()[2]


def run():
    records()
    print("Conductor 120. Checked the angular certificates for groups of eight.")


if __name__ == "__main__":
    run()
