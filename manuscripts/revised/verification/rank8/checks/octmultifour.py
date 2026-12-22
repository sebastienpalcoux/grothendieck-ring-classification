"""Exclude valuation 11/2 at conductor 120 by Gram and arithmetic tests."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def run():
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'octmultifour'
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], cwd=src.parent, stdout=PIPE, check=True, text=True)
        assert result.stdout.splitlines() == [
            'unit classes 32768 with odd projections 32768 reduction at eight 512',
            'q 16 unit subgroup 32768',
            'Orders 4276 groups 13737 extra 24',
            'Gram and arithmetic 319999 291701 68432 9170 9170 6244',
            'Final tests 6244 3144 2620 2620 400 408 48 1762 1326 16 80 0 8',
            'Projective 256 1536 768',
            'Unit shifts 0 tag 2 residues 256 orbits 32 after primes 80648 end 80648 40328 5760 0',
            'Unit shifts 1 tag 2 residues 0',
            'Unit shifts 1 tag 3 residues 1536 orbits 216 after primes 0 end 0 0 0 0',
            'Unit shifts 5 tag 2 residues 768 orbits 96 after primes 120968 end 120968 80644 80642 2',
            'Unit shifts 5 tag 7 residues 768 orbits 96 after primes 0 end 0 0 0 0',
            'Excluded q=16, j=2.',
        ]
    print("Conductor 120. The three rotations, local rows and unit equations exclude valuation 11/2.")


if __name__ == "__main__":
    run()
