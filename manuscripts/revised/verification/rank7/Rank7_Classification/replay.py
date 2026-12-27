#!/usr/bin/env python3
"""Run all finite verifications used in the rank-seven manuscript.
The optional --only flag can be repeated. Use --list to see the groups.
"""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
CHECKS = {
    'inventory': ['catalogue.py', 'tables.py', 'arithmetic_certificate/realized_inventory.py'],
    'integral': ['arithmetic_certificate/odd_check.py',
                 'arithmetic_certificate/small_integral.py',
                 'arithmetic_certificate/group_models.py'],
    'upper': ['arithmetic_certificate/upper_checks.py',
              'arithmetic_certificate/upper_sextic.py',
              'quintic_certificate/conductor11_ring.py'],
    'cubic': ['cubic_certificate/' + s + '.py' for s in
              ('cubic_r23_descent', 'cubic_r23_units')],
    'quartic': ['arithmetic_certificate/' + s + '.py' for s in
                ('quartic_r23_descent', 'quartic_high', 'quartic_high_dyad')],
    'noncommutative': ['arithmetic_certificate/noncommutative.py'],
    'descent': ['arithmetic_certificate/uniform_quadratic.py',
                'arithmetic_certificate/quadratic_two_descent.py'],
    'quadratic': ['arithmetic_certificate/' + s + '.py' for s in
                  ('q_one','q_two','five_four_five_positive',
                   'q_four_residues','near_six','q_repeat','q_multi','q_five_frames')],
    'hecke': ['hecke_module_certificate/' + s + '.py'
              for s in ('verify', 'bridge', 'gram')],
    'star': ['star_certificate/star_morita.py', 'star_certificate/star_rings.py'],
}


def run(script):
    start = time.monotonic()
    p = subprocess.run([sys.executable, '-E', '-B', '-S', '-u', str(ROOT/script),
                        *(['check'] if script=='catalogue.py' else ['--check'] if script=='tables.py' else [])],
                       cwd=ROOT, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT)
    return (p.returncode, p.stdout.decode(errors='replace'),
            time.monotonic()-start)


def main():
    if not __debug__:
        raise SystemExit("Run without -O. The checks include assertions.")
    if sys.version_info < (3,10):
        raise SystemExit("Use Python 3.10 or later.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--list', action='store_true', help='show check groups and exit')
    parser.add_argument('--only', action='append', choices=list(CHECKS),
                        help='select one or more check groups')
    parser.add_argument('--jobs', type=int, default=1, help='number of checks to run concurrently')
    parser.add_argument('-v', '--verbose', action='store_true', help='show every check output')
    args=parser.parse_args()
    if args.jobs < 1:
        parser.error('--jobs must be positive')
    if args.list:
        for name, files in CHECKS.items():
            print(name.ljust(11), ' '.join(Path(x).stem for x in files))
        return
    tasks = [f for name, files in CHECKS.items()
             if args.only is None or name in args.only for f in files]
    for s in tasks:
        if not (ROOT/s).is_file():
            raise SystemExit('Missing certificate '+s)
    failed = []
    start = time.monotonic()
    print('Python',sys.version.split()[0], '  Checks',len(tasks),'  Jobs',args.jobs, flush=True)
    with ThreadPoolExecutor(max_workers=args.jobs) as executor:
        for i,(s,(rc,log,duration)) in enumerate(zip(tasks, executor.map(run,tasks)),1):
            print(f"[{i:2}/{len(tasks)}] {'FAIL' if rc else ' ok '} {duration:6.2f}s  {s}",flush=True)
            if args.verbose or rc:
                print(log.rstrip(), flush=True)
            if rc:
                failed.append(s)
    if failed:
        raise SystemExit('Failures in ' + ', '.join(failed))
    print(f"All {len(tasks)} requested checks passed in {time.monotonic()-start:.1f}s.")


if __name__=='__main__':
    main()
