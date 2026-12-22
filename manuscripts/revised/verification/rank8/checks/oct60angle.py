"""Paired tests at conductor 60. Check arithmetic on individual sample rows.

The full enumeration calls the same residue test via angle60::Engine.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run as execute, PIPE
import os

def examples():
    order = ((1,0,0,0,0,0,0,0),(0,4,0,4,0,0,0,0),
             (0,0,2,0,0,0,2,0),(0,0,0,8,0,4,0,0),
             (0,0,0,0,4,0,0,0),(0,0,0,0,0,8,0,0),
             (0,0,0,0,0,0,4,0),(0,0,0,0,0,0,0,8))
    # The groups T,N,M,R,V are displayed on scale eight.
    rows = [
        (4,8,8,4,4,  8,8,-8,0,0,  0,0,0,0,0,  4,0,-4,-2,-2,  0,8,0,-4,-4),
        (8,8,4,4,4,  8,8,0,0,0,   0,0,0,0,0,  4,0,0,-2,-2,   8,8,-4,-4,-4),
        (8,8,0,4,8,  8,8,8,0,-8,  0,0,0,0,0,  4,0,0,0,-2,    8,8,-8,-4,0),
        (8,8,4,4,4,  8,8,0,0,0,   0,0,0,0,0,  0,0,0,-2,-2,   8,8,-4,-4,-4)]
    data=[len(rows),*(a for w in order for a in w),*(1024*a for w in rows for a in w)]
    return ' '.join(map(str,data))

def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    src=Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as folder:
        binary=Path(folder)/'oct60angle'
        execute([os.environ.get('CXX','c++'),'-std=c++17','-O3',str(src),'-o',str(binary)],check=True)
        reply=execute([str(binary)],input=examples(),text=True,stdout=PIPE,check=True)
    assert tuple(map(int,reply.stdout.split()))==(0,0,1,2)
    print("Conductor 60. Verified the paired test on four individual rows.")
if __name__=='__main__':
    run()
