"""Verify the exact cubic and quartic window 3500 < D <= 100000."""
from pathlib import Path
import os
import subprocess
import sys
import tempfile
from paths import HERE
from cubic_window import run as cubic
from quartic_window import run_file as quartic

def main():
    upper=100000
    with tempfile.TemporaryDirectory(prefix='rank6_degree_window_') as temporary:
        scratch=Path(temporary)
        os.environ['RANK6_CERT_DIR']=str(scratch)
        def generate(name,arguments):
            exe=scratch/name
            subprocess.run(['c++','-O3','-std=c++17',str(HERE/(name+'.cpp')),'-o',str(exe)],check=True)
            outfile=scratch/(name+'.txt')
            with outfile.open('w') as stream:
                subprocess.run([str(exe),*map(str,arguments)],stdout=stream,check=True)
            return outfile
        units=generate('cubic_units_fast',(upper+3,))
        cub=cubic(3500,upper,units)
        assert [(p[0],r,o) for p,aux,c,r,o in cub]==[
         (8820,[],[(196,1568,3136)]),(9261,[(7,7,21)],[]),(13860,[],[(28,196,392)]),(34992,[(3,4,16)],[])]
        quarts=generate('quartic_norm',(upper,39))
        result=quartic(quarts,3500,upper)
        assert sorted((p[0],rr,qq) for alpha,p,rr,qq,g,flip,dc in result)==[
          (7392,[(4,4)],None),(9360,None,(10,20)),(10880,[(4,4)],None),(13056,[(4,4)],None),
          (34500,None,(10,20)),(48960,[(4,4)],None),(63104,[(4,4)],None),
          (69600,[(4,4)],None),(97920,[(4,4)],None)]
        for check in ('cubic_double.py','cubic_34992.py','quartic_frames.py','local_tests.py','half_7392.py','center_34500.py','center_v4.py'):
            subprocess.run([sys.executable,str(HERE/check)],check=True)
    print('All spectra in cubic and quartic degree with 3500 < D <= 100000 are excluded.')
if __name__=='__main__':main()
