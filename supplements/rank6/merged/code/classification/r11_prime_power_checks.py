"""Exact generalized rotations at selected ramified-prime powers."""
from pathlib import Path
import argparse
import json
from r11_near_generalized_rotations import run, generalized_modular, generalized_near

if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('powers',nargs='*',type=int,default=[64,81,125])
    parser.add_argument('--certificate',type=Path,default=Path(__file__).with_suffix('.json'))
    args=parser.parse_args()
    assert args.powers and min(args.powers)>=1
    out={}
    for name,constructor in [('rank18',generalized_modular),('near_group',generalized_near)]:
        out[name]=run(name,constructor(),max(args.powers),args.powers)
    out['scope']='Necessary finite consistency checks; no existence or nonexistence conclusion.'
    args.certificate.write_text(json.dumps(out,indent=2)+'\n')
