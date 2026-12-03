"""Run the portable exact certificate suite, stopping on any failure."""
from pathlib import Path
import subprocess
import sys
import time

HERE=Path(__file__).resolve().parent
STAGES=[
    ('verify_near40.py',),
    ('verify_near_three_channels.py',),
    ('forbidden_channel_frames.py',),
    ('exact_charged_pencil.py',),
    ('verify_shared_partition_scalar.py',),
    ('exact_mixed_cap_system.py',),
    ('exact_mixed_endpoint_coefficient.py',),
    ('exact_endpoint_interference.py',),
    ('exact_qutrit_caps.py',),
    ('exact_qutrit_caps.py','Q'),
    ('exact_real_six_three_planes.py',),
    ('exact_real_v_frame_classification.py',),
    ('exact_cap_local_cubic.py',),
]

def main():
    started=time.monotonic()
    with (HERE/'verification_output.txt').open('w',encoding='utf-8')as log:
        for stage in STAGES:
            title='python '+' '.join(stage)
            print('Running',title,flush=True)
            log.write('\n'+title+'\n');log.flush()
            result=subprocess.run([sys.executable,str(HERE/stage[0]),*stage[1:]],
                                  cwd=HERE,text=True,stdout=log,stderr=subprocess.STDOUT)
            log.flush()
            if result.returncode:
                print('FAILED:',title,'See verification_output.txt.',flush=True)
                return result.returncode
        message=f'All {len(STAGES)} exact certificate stages passed in {time.monotonic()-started:.1f} seconds.'
        print(message,flush=True);log.write('\n'+message+'\n')
    return 0

if __name__=='__main__':raise SystemExit(main())
