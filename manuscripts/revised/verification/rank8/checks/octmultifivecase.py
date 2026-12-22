"""Test radical coefficients for valuation six at conductor 120."""
import os
from functools import lru_cache
from pathlib import Path
from subprocess import run as execute, PIPE
from tempfile import TemporaryDirectory


@lru_cache(maxsize=1)
def verify_all():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    import octmultifivepairbound
    octmultifivepairbound.verify()
    import octmultifivecontactbound
    octmultifivecontactbound.verify()
    import octmultifiveoddbound
    octmultifiveoddbound.verify()
    import octmultifiveblocksbound
    octmultifiveblocksbound.verify()
    import octmultifiveangularbound
    octmultifiveangularbound.verify()
    import octmultifivetriple
    octmultifivetriple.verify()
    import octmultifiveequal
    octmultifiveequal.verify()
    import octmultifiveend
    octmultifiveend.verify()
    src = Path(__file__).resolve().with_name('octmultifiveend.cc')
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'octmultifiveend'
        execute([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                 str(src), '-o', str(exe)], check=True)
        result = execute([str(exe)], cwd=src.parent, stdout=PIPE, check=True, text=True)
        check(result.stdout)
    return True


def check(transcript):
    assert transcript.splitlines() == [
            'unit classes 32768 with odd projections 32768 reduction at eight 512',
            'q 16 unit subgroup 32768',
            'Fixed at three lower endpoint 12985',
            'Orders 5037 groups 121589 extra 120',
            'Gram and arithmetic 3267841 2897936 1217779 508017 507925 335409',
            'Filtered 335409 206245 154969 76858 48358 40014 profiles 59 orders 345 unit classes 1024',
            'Unit mask 6 512 64 8 8 6 2',
            'Unit mask 109 512 64 80642 80642 80642 0',
            'Single mode 288 340 288 2880 576 1728 576',
            'Paired filters 47730 46858 36 5712 308 324 12588 27890 14092 profiles 36 orders 194',
            'Multisets in excluded assignments 98837342 31396652 28912 8440',
            'Contact filters 14092 13220 424 1104 308 404 3446 8638 5030 profiles 23 orders 69',
            'Additional multiset exclusions 7768 76582 218404 18224',
            'Projected support tests 5030 2172 0 0 0 96 2172 2858 profiles 21 orders 68',
            'Projected, common, separated 236988482 136758 18752',
            'Phase 1 336 23664 336',
            'Phase 2 300 38700 300',
            'Phase 3 208 236524 208',
            'Phase 4 166 30180 118',
            'Phase 5 24 1104 0',
            'Phase 6 660 516694 332',
            'Parity and overlap 16160 336',
            'Signs and projections 139440 3673746',
            'Phase tests 2858 1564 profiles 18 orders 38',
            'Block tests 1564 Gram 371 units 5',
            'Profile 1 256 rows 150368 retained 0',
            'Column 8 4570016 384',
            'Column 40 4096 0',
            'Profile 2 204 rows 439396 retained 0',
            'Column 8 16870852 19952',
            'Column 24 4485488 12720',
            'Column 5 34856248 0',
            'Projection 2244 grouped 76416 work 749049 10165897',
            'Block survivors 728 profiles 7 orders 33',
            'Angular profiles 728 tested 96 rows 26112',
            'Multisets 0:62064 1:18288 3:480 4:1088 5:4048 6:256 hard 32 work 40000 777563',
            'Angular survivors 632 profiles 7 orders 33',
            'Mixed profiles 632 tested 400 rows 445888',
            'Mixed orbit tests 1 19068 3520 640 10496',
            'Mixed orbit tests 2 1632 408 0 0',
            'Mixed orbit tests 3 152 80 0 0',
            'Mixed work 192587 215917',
            'Mixed survivors 232 profiles 4 orders 22',
            'Triple profiles 232 tested 24 rows 2904',
            'Triple stage 1 1864 768',
            'Triple stage 2 10808 6944',
            'Triple stage 3 34296 22432',
            'Triple shapes 19432 240 2760 work 9312 4176',
            'Triple survivors 208 profiles 3 orders 21',
            'Four modes 208 tested 12 rows 4566',
            'Four stage 1 290404 103280',
            'Four stage 2 133312 114752',
            'Four stage 3 115760 114752',
            'Four stage 4 114752 114752',
            'Four shapes 14816 99592 344 work 60619 406286',
            'Four survivors 196 profiles 2 orders 18',
            'Equal masses 196 tested 16 rows 12992',
            'Equal stage 1 1597920 5524',
            'Equal stage 2 48196 1932',
            'Equal shapes 2720 1792 48 188 120 24 288 344 1680 252 work 255550 278840',
            'Equal survivors 180 profiles 1 orders 17',
            'Final assignments 180 orders 17 rows 93980 filtered 81668',
            'Final stage 1 15946664 83232',
            'Final stage 2 19743120 37264',
            'Final stage 3 2800336 8458',
            'Final joins 3074448 shapes 342632 10128 8236 498 605346 22758 25270 566 74156 0 0 0 5148 0 0 372',
            'Final contact 124 3164 work 227577 2034554 279',
        ]


def run():
    verify_all()
    print("Conductor 120, valuation six. Positive mass at eight, at most 48358 assignments on 345 orders.")


if __name__ == "__main__":
    run()
