"""Append the immutable Internal13 Library PDF after the new Internal14 addendum.
Usage: python3 append_cumulative.py /path/to/Internal13.pdf
Requires pdfinfo, pdftotext and pdfunite; refuses a different base or existing output.
"""
import hashlib, subprocess as sp, sys, re
from pathlib import Path
d=Path(__file__).resolve().parent
old=Path(sys.argv[1]).resolve()
new=d/'RKTE_Internal14_Report_2026-12-01.pdf'
out=d/'RKTE_Research_Report_Cumulative_Internal14_2026-12-01.pdf'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def pages(p):
    return int(re.search(r'^Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(p)],text=True),re.M)[1])
def txt(p):
    return sp.check_output(['pdftotext','-layout',str(p),'-']).split(b'\x0c')
assert sha(old)=='738080281d3bd215d4da73b88588e42e3ea57bf304cbcc6dbde8e1f6acfec50e'
assert pages(old)==1175 and pages(new)==9
assert not out.exists()
tmp=out.with_suffix('.tmp.pdf')
sp.run(['pdfunite',str(new),str(old),str(tmp)],check=True)
assert pages(tmp)==1184
assert txt(tmp)==txt(new)[:-1]+txt(old)
tmp.rename(out)
print(out,pages(out),sha(out))
