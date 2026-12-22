"""Conductor sixty, class 1791 at h=16. Joint vacuum and signed transfer."""
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import os
import oct60fixed
import oct60gram

def inputs():
    return oct60fixed.inputs()+'\n'.join(oct60gram.inputs().splitlines()[17:])+'\n'

def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    src=Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as folder:
        binary=Path(folder)/'oct60wide'
        execute([os.environ.get('CXX','c++'),'-std=c++17','-O3', str(src),'-o',str(binary)],check=True)
        reply=execute([str(binary)],input=inputs(),text=True,stdout=PIPE,check=True)
    rows=[tuple(map(int,line.split())) for line in reply.stdout.splitlines()]
    assert rows == [(200,384000,384000),
                    (85697,65575,37129,25238,23444,14106),
                    (49,49,49,49,49,48)]
    print("Conductor sixty, class 1791 at h=16. Joint vacuum and transfer leave 14106 tuples in 48 orders.")
if __name__=='__main__':
    run()
