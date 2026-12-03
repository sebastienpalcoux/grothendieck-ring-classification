"""Compile the matrix exhaustion and reproduce the exact field calculation."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
with tempfile.TemporaryDirectory() as temporary:
    work = Path(temporary)
    binary = work / "project"
    subprocess.run(["c++", "-O3", "-std=c++17", str(HERE/"project.cpp"),
                    "-o", str(binary)], check=True)

    def enumerate_mode(mode):
        output = work / f"matrices_{mode}.txt"
        with output.open("w") as stream:
            subprocess.run([str(binary), "270", str(mode)], stdout=stream, check=True)
        count = len(output.read_text().splitlines())
        assert count == (21276, 950, 0, 0)[mode], (mode, count)
        return output

    with ThreadPoolExecutor(4) as pool:
        files = list(pool.map(enumerate_mode, range(4)))
    subprocess.run([sys.executable, str(HERE/"verify.py"), *map(str, files)], check=True)
