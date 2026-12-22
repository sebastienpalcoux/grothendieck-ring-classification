"""The seven nonunit indicators at conductor sixty are positive."""
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory
import os
import oct60wide


def run():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    source = Path(__file__).resolve().with_suffix(".cc")
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"oct60positive"
        execute([os.environ.get("CXX","c++"),"-std=c++17","-O3",
                 str(source),"-o",str(exe)],check=True)
        result = execute([str(exe)],input=oct60wide.inputs(),text=True,
                         stdout=PIPE,check=True)
    rows=[tuple(map(int,line.split())) for line in result.stdout.splitlines()]
    assert rows == [(200,384000,384000),
                    (39,0,256,64), (45,1,256,64), (47,1,256,64),
                    (50,1,512,256), (51,0,256,64), (53,0,256,64),
                    (59,1,512,256), (63,1,256,64), (70,1,256,64),
                    (74,1,256,64)]
    print("Conductor 60. The ten orders passing the negative sign test all violate the congruence at three.")


if __name__=="__main__":
    run()
