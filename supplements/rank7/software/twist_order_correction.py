"""Apply the December 2026 correction to the immutable October census.

This checks the two based-ring identifications and the scope of the change.
The noncategorification proof is mathematical and is given in the manuscript.
"""
import hashlib
import json
from collections import Counter
from itertools import product

CRITERION = 'twist_order_obstruction'
PROOF = 'manuscripts/rank7/papers/inversion_orbifold_model.tex'
# One-based canonical source line, indices of (1,g,h,gh,X,U,V), cyclic group.
CASES = {
    'R7_4_35': (82, (0, 1, 5, 2, 6, 3, 4), False),
    'R7_4_2665': (3980, (0, 1, 6, 2, 5, 3, 4), True),
}
M4_SHA = '00edf884caa59384a1f7b9a91d7273539306443035db5144c02f9bda5bda3d2b'
M4_TABLES_SHA = '6ddea4c66de7fbe077e9552e71e8cf95ec3fec5bbd30a615e68e2d8fcb9ae9c9'
TABLES_SHA = '3a47d36a621a9aad6d0dae9248548b3119efe7a9d5509443fedee2d5b174279a'
ORIGINAL_SHA = '577d5796f92966900def5aaa934f95a4508461967937c4c6d7f7aaab4826e279'
CATALOGUE_SHA = '3ad6c903ec4f3b23c6bf59750f6e1235865bf7842049f57251dbf39e278a639c'


def terms(i, j, cyclic):
    """Simple summands in proof coordinates, repeated with multiplicities."""
    i, j = sorted((i, j))
    if j < 4:  # g^2=h in C4 and g^2=1 in the Klein group
        return [(i + j) % 4 if cyclic else i ^ j]
    if i < 4:
        return [4 if j == 4 else 5 + (j - 5 + i) % 2]
    if i == 4:
        return [0, 1, 2, 3] if j == 4 else [5, 6]
    lines = [1, 3] if (i == j) == cyclic else [0, 2]
    return lines + [4] + [5, 6] * 4


def corrected_prefix(old):
    """Return new records only for the two named historical decisions."""
    result = old.copy()
    for rid, (line, p, cyclic) in CASES.items():
        row = old[line - 1]
        if (row['id'], row['source_line'], row['status']) != (rid, line, 'unitarily_realized'):
            raise ValueError('Unexpected historical decision for ' + rid)
        for i, j in product(range(7), repeat=2):
            expected = Counter(terms(i, j, cyclic))
            for k in range(7):
                if row['tensor'][p[i]][p[j]][p[k]] != expected[k]:
                    raise ValueError(f'{rid}: coefficient mismatch at {(i, j, k)}')
        result[line - 1] = dict(
            row, status='excluded', criterion=CRITERION, model_names=[],
            certificate={'scope': 'general_complex', 'proof': PROOF, 'label': 'thm:twist-order',
                         'date': '2026-12-13', 'basis_permutation_proof_to_census': list(p)},
            existence={level: 'no' for level in
                       ('general', 'pivotal', 'spherical', 'pseudo_unitary', 'unitary')})
    return result


def verify_ledger(old, rows):
    """Reconstruct the pre-correction release, including every M5 decision."""
    if len(old) != 4201 or len(rows) != 10006 or rows[:4201] != corrected_prefix(old):
        raise ValueError('Current prefix differs from the two corrected historical decisions')
    previous = (json.dumps(old + rows[4201:], separators=(',', ':')) + '\n').encode()
    if hashlib.sha256(previous).hexdigest() != ORIGINAL_SHA:
        raise ValueError('October ledger cannot be reconstructed unchanged')


def historical_catalogue(base, models):
    """Insert the withdrawn records at their original zero-based positions."""
    archive = json.loads((base / 'data/history_20261020/withdrawn_models.json').read_bytes())
    restored = models.copy()
    for item in archive['records']:
        restored.insert(item['index'], item['model'])
    original = (json.dumps(restored, indent=2) + '\n').encode()
    if (archive['ledger_sha256'] != ORIGINAL_SHA or
            hashlib.sha256(original).hexdigest() != CATALOGUE_SHA or
            [r for r in restored if r['id'] not in CASES] != models):
        raise ValueError('Cannot reconstruct the October model catalogue')
    return restored


def correction_record():
    return {'old_records_preserved': 4199, 'corrected_ids': list(CASES),
            'unchanged_decisions': 10004, 'unchanged_tensors': 10006,
            'previous_ledger_sha256': ORIGINAL_SHA, 'historical_ledger_sha256': M4_SHA,
            'criterion': CRITERION, 'proof': PROOF,
            'scope': 'All 343 coefficients checked for each of the two corrected rings. '
                     'The categorical obstruction is proved in the manuscript.'}
