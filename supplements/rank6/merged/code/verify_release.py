#!/usr/bin/env python3
"""Replay the explicitly scoped merged rank-six release suites in an isolated copy.

Default: registry checks and the complete exact C5+40 construction.
Use --suite all for every release suite, or --list to see its exact tasks.
This driver does not regenerate the raw 25,421-ring census from scratch.
"""
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from importlib import metadata, util
from pathlib import Path
import argparse
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic

ROOT = Path(__file__).resolve().parent
REGISTRY = (
    'verify_model_table.py', 'verify_rank_three_models.py',
    'verify_integral_simples.py', 'verify_two_selfdual.py',
    'verify_dimension_counts.py', 'verify_self_dual_quadratic.py',
)
CLASSIFICATION = (
    'verify_rank_three_subcategories.py', 'verify_rank_three_models.py',
    'verify_integral_simples.py', 'verify_cubic_profiles.py',
    'verify_cubic_thirteen.py', 'verify_cubic_rotation.py',
    'verify_cubic_thirteen_complete.py', 'verify_cubic_nine_complete.py',
    'verify_cubic_seven_complete.py', 'verify_quartic_conductors.py',
    'verify_quartic_harmonics.py', 'verify_quartic_split.py',
    'verify_quartic_eight_window.py', 'verify_quartic_unequal.py',
    'verify_quartic_equal.py', 'verify_quartic_variance.py',
    'verify_generator_gap.py', 'verify_subcategory_lattices.py',
)
SCOPES = {
    'registry': 'Six exact registry/statistical checks for the completed 61-ring release and its historical census subsets.',
    'c5': 'Exact C5+40 orbit regeneration, complete tensor reconstruction, linear/Gram identities, deterministic CRT proof and classification recount.',
    'sphericality': 'The complete published sphericality driver: 57 top-level checks, including its nested field and interval verifiers.',
    'new-models': 'Klein coefficient category and exact associators; half-E6 direct identities; both Ising/rank-eight bridge modes; complete exact C5+40 construction.',
    'classification': 'The eighteen explicitly listed classification-audit checks; these are not all individual classification programs.',
}
EXPANSIONS = {
    'core': ('registry', 'c5'),
    'all': ('registry', 'sphericality', 'new-models', 'classification'),
}


def task_list(suites, spherical_jobs):
    tasks = {}

    def add(key, path, args=()):
        tasks.setdefault(key, {'id': key, 'script': path, 'arguments': list(args)})

    for suite in suites:
        if suite == 'registry':
            for name in REGISTRY:
                add(name[:-3], 'classification/' + name)
        elif suite == 'classification':
            for name in CLASSIFICATION:
                add(name[:-3], 'classification/' + name)
        elif suite == 'sphericality':
            add('sphericality', 'sphericality/verify.py',
                ('--jobs', str(spherical_jobs), '--verbose'))
        elif suite == 'new-models':
            add('klein_base', 'classification/r9_verify_klein_base.py')
            # No frozen-edge shortcut: compile the exact fusion trees afresh.
            add('klein_exact_field', 'classification/r9_verify_klein_exact_field.py')
            add('half_e6_direct', 'classification/r9_verify_half_direct.py')
            add('ising_bridge', 'classification/r9_verify_ising_bridge.py')
            add('rank_eight_bridge', 'classification/r9_verify_ising_bridge.py', ('--rank-eight',))
            add('c5_40', 'c5_40/run_all_checks.py')
        elif suite == 'c5':
            add('c5_40', 'c5_40/run_all_checks.py')
    return list(tasks.values())


def write_json(path, value):
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_text(json.dumps(value, indent=2) + '\n', encoding='utf-8')
    temporary.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--suite', action='append', choices=tuple(EXPANSIONS) + tuple(SCOPES),
                        help='May be repeated; duplicate tasks run once. Default: core.')
    parser.add_argument('--list', action='store_true', help='Show selected tasks without running them.')
    parser.add_argument('--jobs', type=int, default=2, help='Concurrent top-level tasks (default 2).')
    parser.add_argument('--spherical-jobs', type=int, default=2,
                        help='Workers inside the 57-check sphericality driver (default 2).')
    parser.add_argument('--output', type=Path,
                        help='Log/summary directory outside the frozen code tree; default is a timestamped certification directory beside code.')
    args = parser.parse_args()
    if not __debug__:
        parser.error('Assertions are required: run Python without -O or -OO.')
    if sys.version_info < (3, 10):
        parser.error('Python 3.10 or later is required.')
    if args.jobs < 1 or args.spherical_jobs < 1:
        parser.error('Worker counts must be positive.')
    requested = args.suite or ['core']
    suites = list(dict.fromkeys(s for name in requested for s in EXPANSIONS.get(name, (name,))))
    tasks = task_list(suites, args.spherical_jobs)
    if args.list:
        print(json.dumps({'suites': suites, 'tasks': tasks,
                          'fresh_raw_census_enumeration': False}, indent=2))
        return 0
    missing = [name for name in ('numpy', 'sympy') if util.find_spec(name) is None]
    if missing:
        parser.error('Install dependencies first: python -m pip install numpy sympy; missing ' + ', '.join(missing))
    if 'sphericality' in suites and not shutil.which('c++'):
        parser.error('The sphericality suite requires c++: a C++17 compiler with 128-bit integers (GCC or Clang).')
    for task in tasks:
        if not (ROOT / task['script']).is_file():
            parser.error('Missing task input: ' + task['script'])
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    destination = (args.output or ROOT.parent / 'certification' / ('release-' + stamp)).resolve()
    if destination == ROOT or ROOT in destination.parents:
        parser.error('--output must be outside the frozen code directory.')
    destination.mkdir(parents=True, exist_ok=True)
    if any(destination.iterdir()):
        parser.error('--output must be empty so previous verification records are not overwritten.')
    logs = destination / 'logs'
    logs.mkdir()
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1', OPENBLAS_NUM_THREADS='1',
               MKL_NUM_THREADS='1', OMP_NUM_THREADS='1')
    env.pop('PYTHONOPTIMIZE', None)
    started = monotonic()
    summary = {
        'passed': False, 'complete': False, 'requested_suites': requested, 'expanded_suites': suites,
        'suite_scopes': {s: SCOPES[s] for s in suites},
        'fresh_raw_census_enumeration': False,
        'python': sys.version, 'platform': platform.platform(),
        'packages': {name: metadata.version(name) for name in ('numpy', 'sympy')},
        'task_count': len(tasks), 'tasks': [],
    }
    write_json(destination / 'SUMMARY.json', summary)
    with TemporaryDirectory(prefix='rank6-release-') as temporary:
        work = Path(temporary) / 'code'
        shutil.copytree(ROOT, work, ignore=shutil.ignore_patterns('__pycache__', '*.pyc', '*.pyo'))
        manifest = [{'path': str(p.relative_to(work)), 'bytes': p.stat().st_size,
                     'sha256': hashlib.sha256(p.read_bytes()).hexdigest()}
                    for p in sorted(work.rglob('*')) if p.is_file()]
        write_json(destination / 'INPUT_MANIFEST.json', manifest)

        def run(task):
            entry = dict(task)
            script = work / task['script']
            arguments = list(task['arguments'])
            if task['id'] == 'c5_40':
                arguments += ['--output', str(destination / 'c5_40')]
            command = [sys.executable, '-u', str(script), *arguments]
            log_path = logs / (task['id'] + '.log')
            print('START ' + task['id'], flush=True)
            began = monotonic()
            try:
                with log_path.open('w', encoding='utf-8') as log:
                    process = subprocess.run(command, cwd=script.parent, env=env,
                                             stdout=log, stderr=subprocess.STDOUT, text=True)
                entry['exit_code'] = process.returncode
                entry['passed'] = process.returncode == 0
            except OSError as exc:
                entry['exit_code'] = None
                entry['passed'] = False
                entry['error'] = str(exc)
                log_path.write_text(str(exc) + '\n', encoding='utf-8')
            entry['elapsed_seconds'] = round(monotonic() - began, 3)
            entry['log'] = str(log_path.relative_to(destination))
            print(('PASS ' if entry['passed'] else 'FAIL ') + task['id'] +
                  ' (' + str(entry['elapsed_seconds']) + ' s)', flush=True)
            return entry

        with ThreadPoolExecutor(max_workers=args.jobs) as executor:
            futures = {executor.submit(run, task): task for task in tasks}
            for future in as_completed(futures):
                summary['tasks'].append(future.result())
                summary['elapsed_seconds'] = round(monotonic() - started, 3)
                write_json(destination / 'SUMMARY.json', summary)
    summary['complete'] = True
    summary['passed'] = len(summary['tasks']) == len(tasks) and all(t['passed'] for t in summary['tasks'])
    summary['elapsed_seconds'] = round(monotonic() - started, 3)
    write_json(destination / 'SUMMARY.json', summary)
    print(('PASS' if summary['passed'] else 'FAIL') + ': ' +
          str(sum(t['passed'] for t in summary['tasks'])) + '/' + str(len(tasks)) +
          ' selected release tasks; logs: ' + str(destination), flush=True)
    return 0 if summary['passed'] else 1


if __name__ == '__main__':
    sys.exit(main())
