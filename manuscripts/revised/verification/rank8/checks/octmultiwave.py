"""Check the contact restriction on the two primitive modes 24,120."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import octmultiwavebound as angular
import octmultilow


def check(output):
    assert output.splitlines() == [
        'unit classes 32768 with odd projections 32768 reduction at eight 512',
        'Projections 43354 lattices 623',
        'Profile 2 14 4 -8 16 4 180 1 16 0',
        'Profile 4 8 0 -8 16 283 595576 42 16 0',
        'Profile 4 8 0 -6 12 8 1040 0 0 0',
        'Profile 4 8 0 -6 16 14 1944 0 0 0',
        'Profile 4 8 4 -8 16 34 4794 7 16 0',
        'Profile 4 12 0 -6 16 18 2280 0 0 0',
        'Profile 4 12 4 -6 16 18 1556 0 0 0',
        'Profile 6 6 0 -8 16 23 66816 5 16 0',
        'Profile 6 10 0 -4 16 3 1536 0 0 0',
        'Profile 8 0 0 -8 16 216 265932 33 16 0',
        'Profile 8 0 0 -6 12 58 20336 33 16 3',
        'Profile 8 0 0 -6 16 168 79848 82 16 3',
        'Profile 8 0 4 -8 16 40 5768 20 16 0',
        'Profile 8 4 -4 -4 16 47 2796 0 0 0',
        'Profile 8 4 0 -6 16 20 3792 0 0 0',
        'q 16 unit subgroup 32768',
        'Small 3 204 612 276 92 56 56 56 56 56',
    ]
    rows=[list(map(int,s.split()[1:])) for s in output.splitlines()
          if s.startswith("Profile ")]
    assert {tuple(s[:5]) for s in rows} == angular.EXCLUDED | set(angular.CONTACT)
    assert len(rows)==15
    ordinary = [s for s in rows if tuple(s[:5]) in angular.CONTACT]
    assert sum(s[5] for s in rows)==954 and sum(s[6] for s in rows)==1054194
    assert sum(s[5] for s in ordinary)==804 and sum(s[6] for s in ordinary)==1022750
    assert all(s[8] in (0,16) for s in ordinary)


def run():
    if not __debug__:
        raise SystemExit("Assertions are required")
    angular.verify()
    source=Path(__file__).resolve().with_suffix(".cc")
    path=octmultilow.records(2)
    with TemporaryDirectory() as d:
        exe=Path(d) / source.stem
        execute([os.environ.get("CXX","c++"),"-std=c++17","-O3",
                 str(source),"-o",str(exe)],check=True)
        result=execute([str(exe),str(path)],cwd=source.parent,
                       text=True,stdout=PIPE,check=True)
        check(result.stdout)
    print("Conductor 120. At 24 and 120 nine profiles remain. Every dyadic unit on the common support misses induction at three.")


if __name__=="__main__":
    run()
