"""Independent rank-seven audit and comparisons with a manuscript package."""
import sys, time, tempfile, subprocess, argparse, pathlib, concurrent.futures, shutil
from pathlib import Path
ROOT=Path(__file__).resolve().parent
TASKS={
 'inventory':['inventory','groups','partners','structural'],
 'integral':['integral_all'],
 'upper':['upper_periods','upper_sieve','upper_end'],
 'cubic':['cubic_bound','cubic_shapes','cubic_signed','cubic_end'],
 'quartic':['quartic_fields','quartic_rays','quartic_sizes','quartic_lattice',
            'quartic_bridges','quartic_static','quartic_finite','geometry'],
 'descent':['descent_bases','descent_columns'],
 'quadratic':['triple_scan','pair_sweep','pair_end','pair_stress'],
 'single':['one_arithmetic','one_end','one_unbounded','klein'],
}
LONG=['pair_stress','one_arithmetic','integral_all','quartic_sizes','klein',
      'cubic_shapes','descent_columns','one_end','descent_bases','cubic_end',
      'quartic_lattice','quartic_rays','triple_scan','pair_sweep','pair_end']
def run_one(name,opt,target,logs):
    before=time.monotonic()
    f=ROOT/'auditchecks'/name
    def call(argv):
        return subprocess.run(list(map(str,argv)),cwd=ROOT,stdout=subprocess.PIPE,
          stderr=subprocess.STDOUT,encoding='utf-8',errors='replace')
    if name=='geometry':
        with tempfile.TemporaryDirectory() as temp:
            binary=Path(temp)/'quartic_domains'
            cmd=[opt.cxx,'-std=c++17','-O3','-Wall','-Wextra','-ftrapv']
            if opt.sanitize:
                cmd+=['-fsanitize=undefined','-fno-sanitize-recover=all']
            p=call(cmd+[f.with_suffix('.cpp'),'-o',binary])
            if not p.returncode:
                c=p.stdout
                p=call([binary])
                p.stdout=c+p.stdout
    else:
        cmd=[sys.executable,'-BES','-u',f.with_suffix('.py'),target]
        if name=='groups' and not opt.gap:
            cmd.append(ROOT/'records'/'groups.dat')
        p=call(cmd)
    if logs:(logs/(name+'.log')).write_text(p.stdout,encoding='utf-8')
    return name,p.returncode,p.stdout,time.monotonic()-before
def main():
    if not __debug__ or sys.version_info<(3,10):
        sys.exit('Use Python 3.10 or later with assertions enabled.')
    ctl=argparse.ArgumentParser(description=__doc__)
    ctl.add_argument('--only',action='append',choices=TASKS,help="repeatable section filter")
    ctl.add_argument('--jobs',type=int,default=2,help="maximum number of simultaneous processes")
    ctl.add_argument('--logs',type=Path,help="directory for a new transcript per task")
    ctl.add_argument('--gap',action='store_true',help="run GAP with SmallGrp instead of using saved GAP products")
    ctl.add_argument('--cxx',default='g++',help='C++17 compiler for the interval check')
    ctl.add_argument('--no-cxx',action='store_true',help='explicitly omit the C++ interval check')
    ctl.add_argument('--sanitize',action='store_true',help='add undefined-behavior sanitization during compilation')
    ctl.add_argument('--verbose',action='store_true',help='display task output')
    opt=ctl.parse_args()
    if opt.jobs<1:ctl.error('jobs must be positive')
    program=[t for k,ts in TASKS.items() if not opt.only or k in opt.only for t in ts]
    target=ROOT
    if opt.no_cxx and 'geometry' in program:
        print('SKIP geometry     No independent interval proof in this run.')
        program.remove('geometry')
    if 'geometry' in program and not shutil.which(opt.cxx):ctl.error('C++17 compiler required. Use --no-cxx for a partial run.')
    if opt.gap and not shutil.which('gap'):ctl.error('GAP was requested. Install GAP and SmallGrp, or omit --gap for the saved products.')
    if opt.logs:opt.logs.mkdir(exist_ok=True,parents=True)
    print('Python',sys.version.split()[0],'| tasks',len(program),'| jobs',opt.jobs,flush=True)
    if 'groups' in program:print('Group characters via',('fresh GAP run' if opt.gap else 'saved GAP products'),flush=True)
    before=time.monotonic()
    failed=[]
    with concurrent.futures.ThreadPoolExecutor(max_workers=opt.jobs) as pool:
        jobs=[pool.submit(run_one,t,opt,target,opt.logs) for t in LONG+[t for t in program if t not in LONG] if t in program]
        assert len(jobs)==len(program)
        for i,task in enumerate(concurrent.futures.as_completed(jobs)):
            t,code,output,wall=task.result()
            print('[%02d/%02d] %s %-22s %.2fs'%(i+1,len(program),'FAIL' if code else 'PASS',t,wall),flush=True)
            if opt.verbose or code:print(output.rstrip(),flush=True)
            if code:failed.append(t)
    if failed:sys.exit('Failed checks '+str(failed))
    print('All %d selected audit checks passed in %.1fs.'%(len(program),time.monotonic()-before))
if __name__=='__main__':main()
