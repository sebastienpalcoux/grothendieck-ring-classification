#!/usr/bin/env python3
"""Check the preserved census, the current realization overlay and all 59 tensor matches.

This verifies the imported census and decision identities, not a fresh census
enumeration or a replay of every inherited exclusion. Run from the complete
release, which has census/, code/ and certification/ as sibling directories.
"""
from pathlib import Path
from itertools import permutations, product
from collections import Counter
import argparse
import gzip
import hashlib
import json
import sys


def require(condition, message):
    if not condition:
        raise ValueError(message)


def tensor_match(source, model):
    """Return p with source[i][j][k] = model[p[i]][p[j]][p[k]]."""
    for tail in permutations(range(1, 6)):
        p = (0,) + tail
        if all(source[i][j][k] == model[p[i]][p[j]][p[k]]
               for i, j, k in product(range(6), repeat=3)):
            return list(p)
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    root = args.root.resolve()
    manifest = json.loads((root/'certification/inherited_source_manifest.json').read_text())
    for entry in manifest:
        packed = (root/entry['packaged_path']).read_bytes()
        require(hashlib.sha256(packed).hexdigest() == entry['packaged_sha256'],
                'Packaged source hash mismatch: ' + entry['packaged_path'])
        # The original tensor archive was already gzip-compressed; the JSON
        # and JSONL sources were compressed only for this portable release.
        raw = packed if entry['source_path'].endswith('.gz') else gzip.decompress(packed)
        require(hashlib.sha256(raw).hexdigest() == entry['source_sha256'],
                'Original source hash mismatch: ' + entry['source_path'])
        require(len(raw) == entry['source_bytes'], 'Original source length mismatch')
    census = json.loads(gzip.decompress((root/'census/census_through9.json.gz').read_bytes()))
    decisions = json.loads(gzip.decompress((root/'certification/inherited/decisions_through9_20261029.json.gz').read_bytes()))
    models = json.loads((root/'census/rank6_models.json').read_text())['rings']
    overlay = json.loads((root/'census/current_realization_overlay.json').read_text())
    by_id = {x['id']: x for x in census}
    historical = {x['id']: x for x in decisions}
    require(len(by_id) == len(census) == 25421, 'Census size/ID mismatch')
    require(len(historical) == len(decisions) == 25421 and historical.keys() == by_id.keys(),
            'Decision/census ID mismatch')
    require(dict(Counter(x['m'] for x in census)) ==
            {1:39,2:154,3:384,4:872,5:1582,6:2768,7:3814,8:6999,9:8809},
            'Exact multiplicity count mismatch')
    current = {key: x['status'] for key, x in historical.items()}
    require({x['id'] for x in overlay['transitions']} == {'R6_4_155','R6_8_1660'},
            'Unexpected current transition set')
    for item in overlay['transitions']:
        require(current[item['id']] == item['previous_status'] == 'unresolved',
                'Historical status mismatch')
        require(item['current_status'] == 'unitarily_realized', 'Unexpected transition')
        current[item['id']] = item['current_status']
    statuses = Counter(current.values())
    require(dict(statuses) == {'excluded':25362,'unitarily_realized':58,
                              'spherically_realized_nonpseudounitary':1},
            'Current census status count mismatch')
    require(current['R6_2_124'] == 'spherically_realized_nonpseudounitary',
            'Non-pseudo-unitary exception lost')
    matches = []
    for model in models:
        identity = model.get('atlas_id')
        if identity not in by_id:
            continue
        permutation = tensor_match(by_id[identity]['N'], model['N'])
        require(permutation is not None, 'Full tensor mismatch: ' + identity)
        require(current[identity] != 'excluded', 'Realized model marked excluded: ' + identity)
        matches.append({'id':identity,'census_to_model_permutation':permutation})
    require(len(models) == 61 and len(matches) == 59, '61 = 59 + 2 count mismatch')
    require({x['id'] for x in matches} ==
            {key for key,status in current.items() if status != 'excluded'},
            'Model registry does not cover the current census survivors exactly')
    outside = [x for x in models if x.get('atlas_id') not in by_id]
    require(sorted(x['maximum_multiplicity'] for x in outside) == [16,40],
            'Outside-census multiplicity mismatch')
    report = {'passed':True,'inherited_payload_hashes_verified':len(manifest),
              'raw_census_rings':len(census),'current_census_statuses':dict(statuses),
              'global_realized_rings':len(models),'inside_census':len(matches),
              'outside_census_multiplicities':[16,40],
              'fresh_raw_census_enumeration':False,'fresh_all_exclusions_replay':False,
              'tensor_matches':matches}
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(report, indent=2)+'\n')
    print('PASS: 7 inherited payload identities, 25,421 census rows, 59 exact tensor matches, 61 global models.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
