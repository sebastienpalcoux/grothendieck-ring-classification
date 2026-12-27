"""Run the rank-26 tube calculation at both primes, in the bases of Figure 2."""
from pathlib import Path
from subprocess import run,PIPE,DEVNULL
from tempfile import TemporaryDirectory
import sys
from match_subfactors import require,DATA,HERE

if __name__=='__main__':
    sf=Path(sys.argv[1]) if len(sys.argv)>1 else DATA
    tube=(HERE/'q4tube.gp').read_text()
    second=tube
    for a,b in [('1000039','1000081'),('57980','372246'),('146730','416193'),
                ('143693,823818,830144','287576,334119,603031')]:
        require(second.count(a)==1,'expected unique reduction parameter')
        second=second.replace(a,b)
    with TemporaryDirectory() as td:
        other=Path(td)/'second.gp'
        other.write_text(second)
        cmd=['gp','-fq','-s','1024M',str(sf/'q4.gp'),str(HERE/'q4tube.gp'),str(other)]
        job=run(cmd,stdin=DEVNULL,stdout=PIPE,stderr=PIPE,text=True,check=True)
    require(not job.stderr,job.stderr)
    rows=job.stdout.splitlines()
    require(len(rows)==11 and rows[-3:]==[
            'q4 complete',
            'Rank 26, omega block: 146730 [143693, 823818, 830144] [5, -4, -4]',
            'Rank 26, omega block: 416193 [287576, 334119, 603031] [5, -4, -4]'],
            'two complete reductions required')
    print(*rows[-3:],sep='\n')
