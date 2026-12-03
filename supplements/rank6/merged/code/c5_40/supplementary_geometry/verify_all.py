"""Run the portable exact checks, stopping on the first failed assertion."""
from pathlib import Path
import subprocess
import sys
import time
ROOT=Path(__file__).resolve().parent
STAGES=[
 ('frames',['run_all.py']),
 ('affine_caps',['verify_affine_caps.py']),
 ('cubic_structure',['exact_null_caps.py']),
 ('cubic_structure',['verify_harmonic_caps.py']),
 ('cubic_structure',['exact_cubic_patterns.py']),
 ('cubic_structure',['verify_exact_seven.py']),
 ('cubic_targets',['verify_cubic_target_certificate.py']),
 ('symmetry',['verify_icosahedral_quartics.py']),
 ('further_checks',['verify_frame_triangle_spectra.py']),
 ('further_checks',['exact_v8_anisotropy.py']),
 ('further_checks',['verify_cp_word_traces.py']),
 ('further_checks',['exact_negative_crossing.py']),
]
started=time.monotonic()
with (ROOT/'VERIFICATION_LOG.txt').open('w',encoding='utf-8')as log:
 for folder,args in STAGES:
  title=folder+': python '+' '.join(args)
  print(title,flush=True);log.write('\n'+title+'\n');log.flush()
  result=subprocess.run([sys.executable,*args],cwd=ROOT/'certificates'/folder,
                        text=True,stdout=log,stderr=subprocess.STDOUT)
  log.flush()
  if result.returncode:
   print('FAILED. See VERIFICATION_LOG.txt.',flush=True)
   raise SystemExit(result.returncode)
 message=f'All {len(STAGES)} stages passed in {time.monotonic()-started:.1f} seconds.'
 print(message,flush=True);log.write('\n'+message+'\n')
