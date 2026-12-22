"""Test the orders, moments and signed transfer at conductor 120 and dyadic valuation 15/2."""
import os
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


def run():
    src = Path(__file__).resolve().with_suffix('.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'octmultisecond'
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], stdout=PIPE, check=True, text=True)
        assert result.stdout.splitlines()==[
            'unit classes 32768 with odd projections 32768 reduction at eight 512',
            'q 16 unit subgroup 32768',
            'j 2 after odd tests 35840 spans 462 1872 2840',
            'orders 1781',
            'Order 217 class 286 signed 1',
            'Order 225 class 286 signed 1',
            'Order 233 class 286 signed 1',
            'Order 241 class 286 signed 1',
            'Order 249 class 0 signed 1',
            'Order 255 class 0 signed 1',
            'Order 261 class 0 signed 1',
            'Order 267 class 0 signed 1',
            'Order 742 class 280 signed 1',
            'Order 744 class 280 signed 1',
            'Order 745 class 280 signed 1',
            'Order 746 class 280 signed 1',
            'Order 755 class 280 signed 1',
            'Order 757 class 280 signed 1',
            'Order 768 class 280 signed 1',
            'Order 770 class 280 signed 1',
            'Order 779 class 280 signed 1',
            'Order 780 class 280 signed 1',
            'Order 849 class 280 signed 1',
            'Order 850 class 280 signed 1',
            'Order 853 class 280 signed 1',
            'Order 854 class 280 signed 0',
            'Order 857 class 280 signed 1',
            'Order 858 class 280 signed 0',
            'Order 861 class 280 signed 1',
            'Order 862 class 280 signed 0',
            'Order 1095 class 286 signed 1',
            'Order 1103 class 286 signed 1',
            'Order 1120 class 286 signed 1',
            'Order 1123 class 286 signed 1',
            'Order 1144 class 286 signed 1',
            'Order 1145 class 286 signed 0',
            'Order 1146 class 286 signed 1',
            'Order 1147 class 286 signed 0',
            'Order 1148 class 286 signed 1',
            'Order 1149 class 286 signed 0',
            'Order 1150 class 286 signed 1',
            'Order 1151 class 286 signed 0',
            'Order 1154 class 286 signed 1',
            'Order 1159 class 286 signed 1',
            'Order 1194 class 286 signed 1',
            'Order 1195 class 286 signed 1',
            'Order 1196 class 286 signed 1',
            'Order 1197 class 286 signed 1',
            'Status 0 count 4',
            'Status 1 count 601',
            'Status 2 count 721',
            'Status 3 count 67',
            'Status 280 count 18',
            'Status 286 count 22']
        print(result.stdout,end='')


if __name__=='__main__':
    run()
