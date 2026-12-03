"""Paths shared by the exact rank-six degree-window checks."""
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
for base in HERE.parents:
    for directory in (base, base / 'classification'):
        if (directory / 'verify_cubic_600.py').is_file():
            sys.path.insert(0, str(directory))
            break
    else:
        continue
    break
else:
    raise FileNotFoundError('The existing cubic and quartic classification verifiers are required.')

def data(name):
    return HERE / name

def cache_file(name):
    return Path(os.environ['RANK6_CERT_DIR']) / name
