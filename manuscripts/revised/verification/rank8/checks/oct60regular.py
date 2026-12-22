"""Verify the additional test for a pure orbit of size four at conductor 60."""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run as execute, PIPE
from oct60angle import examples
import os

def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    src=Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as folder:
        binary=Path(folder)/'oct60regular'
        execute([os.environ.get('CXX','c++'),'-std=c++17','-O3',str(src),'-o',str(binary)],check=True)
        reply=execute([str(binary)],input=examples(),text=True,stdout=PIPE,check=True)
    assert tuple(map(int,reply.stdout.split()))==(2,0,1,2)
    print("Conductor 60. Verified the 512 residues and the additional test on four individual rows.")
if __name__=='__main__':
    run()
