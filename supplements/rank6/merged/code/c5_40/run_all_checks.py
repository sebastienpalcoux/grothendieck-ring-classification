"""Regenerate and verify the exact C5+40 construction from a fresh directory.

Run with ordinary Python (not -O), NumPy, and optionally SymPy. The only
optional step is the classification-data recount, selected by
--skip-classification. All mathematical existence checks always run.
"""
from pathlib import Path
import argparse
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent
EXPECTED_INPUT_SHA256 = '4eeaa8521ab19f8d88b4372ab6153272103ea8cba18799a1e508383ec091ac0b'
EXPECTED_PAYLOAD_SHA256 = '579d5a881fed407899107896df55bfd637222f2c79493702d549bce934c25bc6'


def main():
    if not __debug__:
        raise RuntimeError('Assertions are required; run Python without -O.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--skip-classification', action='store_true',
                        help='Run all existence checks; omit the separate SymPy recount.')
    parser.add_argument('--output', type=Path, default=ROOT / 'verification_output')
    args = parser.parse_args()
    destination = args.output.resolve()
    destination.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()
    steps = []
    source = ROOT / 'exact_construction'
    tensor = source / 'exact_izumi_tensor.json'
    digest = hashlib.sha256(tensor.read_bytes()).hexdigest()
    assert digest == EXPECTED_INPUT_SHA256, 'Certified tensor file changed.'
    frozen = json.loads(tensor.read_text())
    payload = {'values': frozen['values'], 'indices': frozen['indices']}
    payload_digest = hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(',', ':')).encode()).hexdigest()
    assert payload_digest == EXPECTED_PAYLOAD_SHA256
    with (destination / 'VERIFICATION_LOG.txt').open('w', encoding='utf-8') as log:
        def run(title, command, cwd):
            print(title, flush=True)
            log.write('\n' + title + '\n')
            log.flush()
            t = time.monotonic()
            process = subprocess.Popen([sys.executable, *map(str, command)], cwd=cwd,
                                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                       text=True, bufsize=1)
            for line in process.stdout:
                log.write(line)
                log.flush()
                if line.startswith(('Completed prime', 'Exact full tensor constructed:', 'Every equation')):
                    print(line.rstrip(), flush=True)
            code = process.wait()
            if code:
                raise RuntimeError(f'{title} failed with exit code {code}; see {destination / "VERIFICATION_LOG.txt"}.')
            steps.append({'stage': title, 'passed': True, 'elapsed_seconds': time.monotonic() - t})

        with tempfile.TemporaryDirectory(prefix='c5_40_exact_') as dirname:
            work = Path(dirname)
            for name in ['exact_izumi_orbits.py', 'exact_izumi_tensor.py',
                         'verify_exact_izumi_linear_gram.py', 'verify_exact_izumi_crt.py']:
                shutil.copy2(source / name, work / name)
            run('1. Regenerate all mode positions from the 136 printed representatives',
                ['exact_izumi_orbits.py', '--export', '.', '--compare-g0', source / 'exact_izumi_g0.json',
                 '--compare-modes', source / 'exact_izumi_mode_indices.json'], work)
            run('2. Reconstruct the complete tensor by exact rational arithmetic', ['exact_izumi_tensor.py'], work)
            rebuilt = json.loads((work / 'exact_izumi_tensor.json').read_text())
            for key in ['basis', 'relations', 'values', 'indices']:
                assert rebuilt[key] == frozen[key], f'Reconstruction differs in {key}.'
            print('Every rational coefficient and array index agrees with the frozen tensor.', flush=True)
            regeneration = {'passed': True, 'input_sha256': digest,
                            'values_and_indices_sha256': payload_digest,
                            'compared_exactly': ['basis', 'relations', 'values', 'indices'],
                            'distinct_values': len(frozen['values']), 'orbit_representatives': 136,
                            'arithmetic': 'Exact fractions; independently regenerated positions; no numerical input.'}
            (destination / 'orbit_and_tensor_regeneration.json').write_text(json.dumps(regeneration, indent=2) + '\n')
            run('3. Independently verify every linear and Gram identity',
                ['verify_exact_izumi_linear_gram.py', tensor], work)
            direct = json.loads((work / 'verify_exact_izumi_linear_gram.json').read_text())
            assert direct['passed']
            shutil.copy2(work / 'verify_exact_izumi_linear_gram.json', destination / 'linear_gram.json')
            run('4. Verify the complete system and deterministic CRT lifting bound',
                ['verify_exact_izumi_crt.py', '--tensor', tensor, '--output', destination / 'complete_crt.json'], work)
            crt = json.loads((destination / 'complete_crt.json').read_text())
            assert crt['passed'] and crt['tensor_sha256'] == EXPECTED_INPUT_SHA256
            assert len(crt['primes']) == 3 and all(len(p['evaluations']) == 64 for p in crt['primes'])
            assert crt['crt_product'] > 2 * crt['coefficient_height_bound']
        if not args.skip_classification:
            run('5. Recompute the affected 61-ring classification counts',
                [ROOT / 'classification_data/verify_completed_ring_data.py',
                 '--input', ROOT / 'classification_data/rank6_models_round12.json',
                 '--output', destination / 'classification_counts.json'], ROOT)
            assert json.loads((destination / 'classification_counts.json').read_text())['passed']
        summary = {'passed': True, 'tensor_sha256': digest,
                   'values_and_indices_sha256': payload_digest,
                   'elapsed_seconds': time.monotonic() - start, 'stages': steps,
                   'classification_recount_included': not args.skip_classification,
                   'conclusion': 'Exact reconstruction and every Izumi equation verified in characteristic zero.'}
        (destination / 'SUMMARY.json').write_text(json.dumps(summary, indent=2) + '\n')
        message = f'PASS: all {len(steps)} stages completed in {summary["elapsed_seconds"]:.1f} seconds.'
        print(message, flush=True)
        log.write('\n' + message + '\n')


if __name__ == '__main__':
    main()
