"""Replay the rank-seven proof. Optional separate replay of all public v3 checks."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
from pathlib import Path
import sys
import subprocess
import time


ROOT = Path(__file__).resolve().parent
BASE = ROOT/'baseline'
NEW = ROOT/'checks'
def old(*names):
    return [(BASE/'arithmetic_certificate'/(s+'.py'),) for s in names]

def new(*names):
    return [(NEW/(s+'.py'),) for s in names]

GROUPS = {
    'quartic': new('quartic')+old('quartic_r23_descent','quartic_high','quartic_high_dyad'),
    'cubic': new('cubic')+[(BASE/'cubic_certificate'/(s+'.py'),)
                          for s in ('cubic_r23_descent','cubic_r23_units')],
    'quadratic': new('two','three','repeat','one','tail','extra')+
                  old('uniform_quadratic','quadratic_two_descent','q_four_residues',
                      'near_six','q_multi','five_four_five_positive'),
    'integral': new('integral','strict')+old('group_models'),
    'upper': old('upper_checks','upper_sextic')+
             [(BASE/'quintic_certificate'/'conductor11_ring.py',)],
    'inventory': [(BASE/'catalogue.py','check'), (BASE/'tables.py','--check')]+
                 old('realized_inventory')+new('local','models','lower','planes')+
                 [(ROOT/'companions'/'spider'/'spider.py',)]
}


def run(job):
    script,*args = job
    root = BASE if BASE in script.parents else ROOT
    t=time.monotonic()
    p=subprocess.run([sys.executable,'-B','-E','-S','-u',str(script),*args],
                     cwd=root, stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                     encoding='utf-8',errors='replace')
    return p.returncode,p.stdout,time.monotonic()-t


def main():
    if not __debug__ or sys.version_info<(3,10):
        raise SystemExit("Use Python 3.10+ with assertions enabled")
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,default=1)
    parser.add_argument('--only',action='append',choices=list(GROUPS))
    parser.add_argument('--verbose',action='store_true')
    parser.add_argument('--original',action='store_true',
                        help='also rerun all checks from the original v3 archive')
    a=parser.parse_args()
    if not 1<=a.jobs:
        parser.error("Number of jobs must be positive")
    t=time.monotonic()
    files=0
    for line in (BASE/'SHA256SUMS').read_text().splitlines():
        h,s=line.split(None,1)
        assert sha256((BASE/s).read_bytes()).hexdigest()==h,s
        files+=1
    task=[p for name,ts in GROUPS.items() if not a.only or name in a.only for p in ts]
    if a.original:
        task.append((BASE/'replay.py','--jobs',str(a.jobs),'--verbose'))
    print('CPython',sys.version.split()[0], '| archived checksums verified',files,
          '| tasks',len(task),'| jobs',a.jobs,flush=True)
    failed=[]
    with ThreadPoolExecutor(max_workers=a.jobs) as workers:
        todo={workers.submit(run,j):j for j in task}
        for i,f in enumerate(as_completed(todo),1):
            s=todo[f][0].relative_to(ROOT)
            code,log,duration=f.result()
            print(f'[{i:02}/{len(task)}]', 'FAIL' if code else 'PASS',s,
                  f'{duration:.2f}s',flush=True)
            if code or a.verbose:
                print(log.rstrip(),flush=True)
            if code:
                failed.append(s)
    if failed:
        raise SystemExit('Failed scripts '+str(failed))
    print(f'All {len(task)} tasks passed in {time.monotonic()-t:.2f}s.')


if __name__=='__main__':
    main()
