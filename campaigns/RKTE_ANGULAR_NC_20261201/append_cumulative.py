"""Merge the exact base and addenda; do not modify source PDFs."""
import sys,hashlib
from pathlib import Path
import fitz
base,add,out=map(Path,sys.argv[1:4])
assert hashlib.sha256(base.read_bytes()).hexdigest()=='738080281d3bd215d4da73b88588e42e3ea57bf304cbcc6dbde8e1f6acfec50e'
with fitz.open(base) as a,fitz.open(add) as b,fitz.open() as m:
 assert len(a)==1175 and len(b)==26
 m.insert_pdf(a); m.insert_pdf(b)
 toc=a.get_toc()
 toc.extend([[1,'Internal14 and Internal15 (parallel completed workstreams)',1176],[2,'Internal14',1176],[2,'Internal15',1185],[1,'Angular NC sibling (Internal14 parent)',1194]])
 m.set_toc(toc);m.save(out,garbage=3,deflate=True)
with fitz.open(out) as m:
 assert len(m)==1201
 assert 'Angular-resolved' in m[1193].get_text()
 print(len(m),hashlib.sha256(out.read_bytes()).hexdigest())
