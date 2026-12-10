"""Draw the common rooted principal graph from the connection incidence and duality data."""
import argparse
from collections import deque
from itertools import permutations
from pathlib import Path

from connection57 import P, Q, star, ds


EVEN_ISO = (0, 2, 1, 6, 3, 4, 5)
ODD_ISO = (0, 1, 5, 3, 4, 2, 6)
PRINCIPAL_DEPTH_FIVE = (2, 4, 5, 6)
PRINCIPAL_DEPTH_SIX = (3, 6, 5, 4)


def check_isomorphism():
    """Find every root-preserving incidence isomorphism by matching column supports."""
    dual_columns = {frozenset(i for i, row in enumerate(Q) if j in row): j
                    for j in range(7)}
    assert len(dual_columns) == 7
    matches = []
    for image in permutations(range(1, 7)):
        even = (0,) + image
        columns = [frozenset(even[i] for i, row in enumerate(P) if j in row)
                   for j in range(7)]
        if all(column in dual_columns for column in columns):
            odd = tuple(dual_columns[column] for column in columns)
            assert len(set(odd)) == 7
            matches.append((even, odd))
    assert matches == [(EVEN_ISO, ODD_ISO)]
    assert all(EVEN_ISO[star[i]] == ds[EVEN_ISO[i]] for i in range(7))
    assert all(ODD_ISO[ODD_ISO[j]] == j for j in range(7))
    top, second, third, fourth = PRINCIPAL_DEPTH_FIVE
    assert tuple(ODD_ISO[j] for j in PRINCIPAL_DEPTH_FIVE) == (third, second, top, fourth)
    assert all(ODD_ISO[j] == j for j in range(7) if j not in (top, third))


def layout(incidence, even_trunk, odd_order, even_order, involution):
    columns = [(0,), (0,), (even_trunk[0],), (1,), (even_trunk[1],),
               odd_order, even_order, (3,)]
    terminal_parent = next(i for i, neighbors in enumerate(incidence) if 3 in neighbors)
    heights_six = (1.6, 0.8, 0.0, -0.8)
    rows = [(0,), (0,), (0,), (0,), (0,), (1.2, 0.4, -0.4, -1.2),
            heights_six, (heights_six[even_order.index(terminal_parent)],)]
    positions = {(depth % 2, label): (depth, y)
                 for depth, labels in enumerate(columns)
                 for label, y in zip(labels, rows[depth], strict=True)}
    edges = [((0, even), (1, odd)) for even, neighbors in enumerate(incidence)
             for odd in neighbors]
    neighbors = {v: [] for v in positions}
    for u, v in edges:
        neighbors[u].append(v)
        neighbors[v].append(u)
    root = (0, 0)
    depth = {root: 0}
    queue = deque([root])
    while queue:
        u = queue.popleft()
        for v in neighbors[u]:
            if v not in depth:
                depth[v] = depth[u] + 1
                queue.append(v)
    assert len(positions) == len(edges) == len(depth) == 14
    assert all(depth[v] == xy[0] for v, xy in positions.items())
    assert all(positions[0,i][0] == positions[0,j][0] and involution[j] == i
               for i,j in enumerate(involution))
    return positions, edges


def draw(ax):
    from matplotlib.path import Path as Curve
    from matplotlib.patches import PathPatch

    positions, edges = layout(P, (2, 1), PRINCIPAL_DEPTH_FIVE, PRINCIPAL_DEPTH_SIX, star)
    black = "#151515"
    red = "#bb262c"
    for u, v in edges:
        a, b = positions[u], positions[v]
        ax.plot([a[0], b[0]], [a[1], b[1]], color=black, linewidth=0.95)
    for i, j in enumerate(star):
        x, y = positions[0,i]
        if i == j:
            ax.plot([x, x], [y, y + 0.30], color=red, linewidth=1.3,
                    solid_capstyle="round")
        elif i < j:
            y2 = positions[0,j][1]
            step = (y2-y)/4
            path = Curve([(x,y), (x+0.30,y+step), (x+0.30,y2-step), (x,y2)],
                         [Curve.MOVETO, Curve.CURVE4, Curve.CURVE4, Curve.CURVE4])
            ax.add_patch(PathPatch(path, fill=False, edgecolor=red, linewidth=1.3))
    ax.scatter(*zip(*positions.values()), s=22, color=black, linewidths=0, zorder=3)
    ax.set(xlim=(-0.24,7.25), ylim=(-1.40,2.10), aspect="equal")
    ax.axis("off")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="PDF or PNG output path")
    target = parser.parse_args().output
    check_isomorphism()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(4.8, 2.2))
    fig.subplots_adjust(left=0.01, right=0.99, bottom=0.01, top=0.99)
    draw(ax)
    kwargs = {"metadata":{"CreationDate":None,"ModDate":None}} if target.suffix == ".pdf" else {}
    fig.savefig(target, dpi=200, facecolor="white", **kwargs)
    plt.close(fig)


if __name__ == "__main__":
    main()
