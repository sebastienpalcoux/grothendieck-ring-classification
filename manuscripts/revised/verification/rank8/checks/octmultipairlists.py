"""Count the disjoint sublists after the four quarter masses are excluded."""
from pathlib import Path


def records(path):
    data = Path(path).read_bytes()
    assert len(data) % 14 == 0
    group = {data[i:i + 14] for i in range(0, len(data), 14)}
    assert 14 * len(group) == len(data)
    return group


def count(catalog, trace, first=None, second=None, third=None):
    """Use a verified replacement sublist, None to keep, False to discard."""
    if not __debug__:
        raise SystemExit("Assertions required")
    rows = [tuple(map(int, s.split())) for s in Path(catalog).read_text().splitlines()]

    def position(x):
        j = x[0] + 256 * x[1] - 1
        assert 0 <= j < len(rows)
        return j

    groups = [set(), set(), set()]
    for x in records(trace):
        p = rows[position(x)][3:20]
        h = sum(1 << k for k, z in enumerate(p[3:7]) if z)
        assert h in (3, 9)
        if h == 3:
            group = 0
        elif x[13] == 32:
            group = 1
            assert tuple(p[k] for k in (12, 13, 8, 9)) == tuple(
                2048 * z for z in (8, 24, -10, 32))
        else:
            group = 2
        groups[group].add(x)
    assert [len(t) for t in groups] == [444, 180, 48]
    assert [sum(position(x) + 1 == i for x in groups[1])
            for i in (7848, 8098)] == [72, 108]

    for i, target in enumerate((first, second, third)):
        if target is not None:
            subset = set() if target is False else records(target)
            assert subset <= groups[i]
            groups[i] = subset
    positions = {position(x) for g in groups for x in g}
    return (sum(map(len, groups)), len(positions),
            len({rows[j][0] for j in positions}),
            len({rows[j][20:] for j in positions}))
