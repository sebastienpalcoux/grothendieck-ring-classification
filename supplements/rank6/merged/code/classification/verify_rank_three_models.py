"""Compare every rank-three fusion subring across the complete model registry."""
import collections
import itertools
import json
from pathlib import Path


def classify(N, subset):
    if any(N[a][b][c] for a in subset for b in subset for c in range(6) if c not in subset):
        return None
    if not all(any(N[a][b][0] for b in subset) for a in subset):
        return None
    invertibles = [a for a in subset if any(sum(N[a][b]) == N[a][b][0] == 1 for b in subset)]
    if len(invertibles) == 3:
        return 'C3'
    if len(invertibles) == 1:
        return 'Ad(SU(2)5)'
    (x,) = set(subset) - set(invertibles)
    assert all(N[x][x][i] == 1 for i in invertibles)
    return ('Ising', 'Rep(S3)', 'half-E6')[N[x][x][x]]


def main():
    root = Path(__file__).resolve().parent.parent
    models = json.loads((root / 'rank6_models.json').read_text())['rings']
    classes = collections.defaultdict(set)
    for index, model in enumerate(models):
        for a, b in itertools.combinations(range(1, 6), 2):
            kind = classify(model['N'], (0, a, b))
            if kind:
                classes[kind].add(index)
    assert {k: len(v) for k, v in classes.items()} == {
        'C3': 4, 'Ising': 8, 'Rep(S3)': 6, 'half-E6': 9, 'Ad(SU(2)5)': 2}
    assert len(set.union(*classes.values())) == 27
    assert {models[i]['atlas_id'] for i in classes['Ising'] & classes['half-E6']} == {
        'R6_2_14', 'R6_2_75'}
    print(f'All {10 * len(models)} triples tested. Exactly 27 distinct ambient rings.')


if __name__ == '__main__':
    main()
