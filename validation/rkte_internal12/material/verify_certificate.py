"""Replay the fixed, continuous-rate G30M certificate without optimization."""
from pathlib import Path
import argparse,json
from compose_eos.rkte_relaxation_certificate import verify

if __name__=='__main__':
    root=Path(__file__).resolve().parent
    p=argparse.ArgumentParser();p.add_argument('--precision',type=int,default=60)
    p.add_argument('--output',type=Path,default=root/'fixed_verification.json')
    a=p.parse_args()
    print(json.dumps(verify(root/'data/gfz_fs1.json',root/'certificate.json',
                           root/'interval_partition.json',a.output,a.precision),indent=2))
