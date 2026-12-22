"""Conductor 60. Integral square root of five at dyadic index sixteen."""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run as execute, PIPE
import os
from oct60base import units, algebra

def run():
    if not __debug__:
        raise SystemExit('Use Python without -O or PYTHONOPTIMIZE')
    # Upper bounds for the radicals, on scale one million.
    for a,b,c in [(447214,1,5),(544332,40,135),(620633,52,135),
                  (516398,4,15),(866026,9,12),(577351,4,12),
                  (1612452,52,20),(894428,16,20),(387299,9,60),(258199,4,60)]:
        assert a*a*c>=b*10**12
    assert 447213**2*5 < 10**12
    data=list(units)+[(k,)+v for k,v in algebra().items()]
    text=''.join(' '.join(map(str,row))+'\n' for row in data)
    src=Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as folder:
        binary=Path(folder)/'oct60root'
        execute([os.environ.get('CXX','c++'),'-std=c++17','-O3',str(src),'-o',str(binary)],check=True)
        reply=execute([str(binary)],input=text,text=True,stdout=PIPE,check=True)
    counts=tuple(map(int,reply.stdout.split()))
    assert counts==(1536,61440,1024,35,72816,16649216,14707656,5464,408,408)
    print("Conductor 60, h=16, class 1791. The order cannot contain the square root of five.")
if __name__=='__main__':
    run()
