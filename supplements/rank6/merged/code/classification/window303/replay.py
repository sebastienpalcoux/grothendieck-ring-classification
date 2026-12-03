"""Reproduce the projected matrices, associativity test and number fields at 303."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
with tempfile.TemporaryDirectory() as temporary:
    work = Path(temporary)
    for name in ("project","products"):
        subprocess.run(["c++","-O3","-std=c++17",str(HERE/(name+".cpp")),
                        "-o",str(work/name)],check=True)

    def enumerate_mode(mode):
        path = work / f"mode_{mode}.txt"
        with path.open("w") as target:
            subprocess.run([str(work/"project"),"303",str(mode)],stdout=target,check=True)
        count = len(path.read_text().splitlines())
        assert count == (213699,10175,0,0)[mode], (mode,count)
        return path

    with ThreadPoolExecutor(4) as pool:
        paths = list(pool.map(enumerate_mode,range(4)))
    outputs = []
    for mode in (0,1):
        path = work / f"products_{mode}.txt"
        with paths[mode].open() as source, path.open("w") as target:
            subprocess.run([str(work/"products")],stdin=source,stdout=target,check=True)
        outputs.append(path)
    subprocess.run([sys.executable,str(HERE/"verify.py"),*map(str,outputs)],check=True)
