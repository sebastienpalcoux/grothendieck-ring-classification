"""Recompute the consequences of the realized 61-ring multiplication data."""
from pathlib import Path
from collections import Counter
import argparse
import json
import sympy as sp


def verify(path):
    models = json.loads(path.read_text())['rings']
    assert len(models) == 61
    degrees = Counter()
    multiplicities = Counter()
    field5 = nonselfdual = two_selfdual = unique_generator = no_generator = 0
    dominant = []
    X = sp.Symbol('X')
    for ring in models:
        N = ring['N']
        assert len(N) == 6 and all(len(M) == 6 and all(len(row) == 6 for row in M) for M in N)
        duals = []
        for i in range(6):
            candidates = [j for j in range(6) if N[i][j][0] == 1]
            assert len(candidates) == 1
            duals.append(candidates[0])
        fixed = sum(i == duals[i] for i in range(6))
        nonselfdual += fixed < 6
        two_selfdual += fixed == 2
        generators = []
        for i in range(6):
            support = {0, i}
            while True:
                new = support | {k for j in support for k in range(6) if N[i][j][k]}
                if new == support:
                    break
                support = new
            if len(support) == 6:
                generators.append(i)
        unique_generator += len(generators) == 1
        no_generator += len(generators) == 0
        mu = max(v for M in N for row in M for v in row)
        multiplicities[mu] += 1
        matrices = [sp.Matrix(M) for M in N]
        casimir = sum((M * M.T for M in matrices), sp.zeros(6))
        factors = sp.factor_list(casimir.charpoly(X).as_expr(), X)[1]
        isolated = []
        for f, _ in factors:
            for (lo, hi), _ in sp.Poly(f, X).intervals(eps=sp.Rational(1, 10000)):
                isolated.append((lo, hi, f))
        lo, hi, f = max(isolated, key=lambda entry: entry[0] + entry[1])
        degree = int(sp.degree(f, X))
        degrees[degree] += 1
        if degree == 2:
            disc = int(sp.discriminant(f, X))
            squarefree = sp.prod(p for p, e in sp.factorint(disc).items() if e % 2)
            field5 += squarefree == 5
        dominant.append({'id': ring['atlas_id'], 'factor': str(f),
                         'lower': str(lo), 'upper': str(hi)})
    assert degrees == {1: 21, 2: 27, 3: 4, 4: 7, 6: 2}
    assert field5 == 10
    assert (nonselfdual, two_selfdual, unique_generator, no_generator) == (24, 6, 15, 4)
    assert multiplicities == {1: 21, 2: 22, 3: 3, 4: 6, 5: 1, 6: 3, 7: 2, 8: 1, 16: 1, 40: 1}
    top = next(entry for entry in dominant if entry['id'] == 'C5+40')
    assert top['factor'] == 'X**2 - 1620*X + 8100'
    assert all(sp.Rational(entry['upper']) < sp.Rational(top['lower'])
               for entry in dominant if entry['id'] != 'C5+40')
    N = next(ring['N'] for ring in models if ring['atlas_id'] == 'C5+40')
    for i in range(5):
        for j in range(5):
            assert N[i][j] == [int(k == (i + j) % 5) for k in range(6)]
        assert N[i][5] == N[5][i] == [0, 0, 0, 0, 0, 1]
    assert N[5][5] == [1, 1, 1, 1, 1, 40]
    return {'passed': True, 'rings': 61, 'dimension_degree_counts': dict(sorted(degrees.items())),
            'sqrt5_field_count': int(field5), 'maximum_multiplicity_counts': dict(sorted(multiplicities.items())),
            'nonselfdual_rings': nonselfdual, 'exactly_two_selfdual_rings': two_selfdual,
            'unique_simple_generator_rings': unique_generator, 'no_simple_generator_rings': no_generator,
            'maximum_global_dimension': '810+360*sqrt(5)', 'maximum_fusion_coefficient': 40,
            'dimension_maximizer': 'C5+40', 'dominant_factors': dominant,
            'scope': 'Exact consequences of the supplied multiplication data; the inherited classification proofs and the other categorical models are not re-proved here.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=Path(__file__).with_name('rank6_models_round12.json'))
    parser.add_argument('--output', type=Path, default=Path(__file__).with_name('Round_12_Classification_Counts.json'))
    args = parser.parse_args()
    report = verify(args.input)
    args.output.write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({k: v for k, v in report.items() if k != 'dominant_factors'}, indent=2))
