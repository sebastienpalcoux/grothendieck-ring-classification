"""Test a simultaneous trace equation at conductor 120 and dyadic valuation 15/2."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def run():
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'octmultiunittrace'
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], stdout=PIPE, check=True, text=True)
        assert result.stdout.splitlines()==[
            'unit classes 32768 with odd projections 32768 reduction at eight 512',
            'q 16 unit subgroup 32768',
            'j 2 after odd tests 35840 spans 462 1872 2840',
            'orders 1781',
            'Projective classes 1664, up to G 256',
            '7 63424',
            '3 251712',
            '11 8822208',
            '241 5619488',
            '31 1772700',
            '5 3477292',
            '29 45081668',
            '41 61646508',
            '13 52161780',
            '71 21419776',
            '3361 5992910',
            '19 23627960',
            '2521 5960214',
            '17 7549894',
            '1009 31890',
            '20161 13',
            '2689 5',
            '13441 5',
            '26881 10',
            '127 10',
            '769 5',
            '23041 5',
            '7681 5',
            '15361 10',
            'After 64 10, distinct with translates 32',
            'Order 225 retained 1',
            'Order 241 retained 1',
            'Order 1103 retained 0',
            'Order 1120 retained 1',
            'Order 1145 retained 1',
            'Order 1146 retained 0',
            'Order 1147 retained 1',
            'Order 1148 retained 0',
            'Order 1149 retained 1',
            'Order 1151 retained 1',
            'Order 1195 retained 1',
            'Order 1197 retained 1',
        ]
    print("Conductor 120, valuation 15/2. The unit trace and moments leave at most nine orders.")


if __name__ == "__main__":
    run()
