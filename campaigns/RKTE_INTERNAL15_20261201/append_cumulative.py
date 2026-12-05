"""Usage: python append_cumulative.py /path/to/exact_Internal13.pdf"""
import hashlib, pathlib, re, subprocess, sys, tempfile
p=pathlib.Path(__file__).resolve().parent
base=pathlib.Path(sys.argv[1]).resolve()
add=p/"RKTE_Internal14_15_Combined_Addenda_2026-12-01.pdf"
out=p/"RKTE_Research_Report_Cumulative_Internal15_2026-12-01.pdf"
def sha(f): return hashlib.sha256(f.read_bytes()).hexdigest()
def pages(f):
    s=subprocess.check_output(["pdfinfo",str(f)],text=True)
    return int(re.search(r"^Pages:\s+(\d+)",s,re.M)[1])
def geometry(f):
    s=subprocess.check_output(["pdfinfo","-f","1","-l",str(pages(f)),str(f)],text=True)
    return re.findall(r"^Page\s+\d+\s+(?:size|rot):\s*(.*)$",s,re.M)
def content(f):
    return subprocess.check_output(["pdftotext","-layout",str(f),"-"]).split(b"\f")
assert sha(base)=="738080281d3bd215d4da73b88588e42e3ea57bf304cbcc6dbde8e1f6acfec50e"
assert sha(add)=="1d560da1b179c1dc4eea5b9e679cd83ab2488a52d31a9df22653cc2e18c03a53"
assert pages(base)==1175 and pages(add)==18
if out.exists(): raise FileExistsError(out)
with tempfile.TemporaryDirectory(dir=p) as t:
    f=pathlib.Path(t)/"merged.pdf"
    subprocess.run(["pdfunite",str(add),str(base),str(f)],check=True)
    assert pages(f)==1193
    assert content(f)==content(add)[:-1]+content(base)
    assert geometry(f)==geometry(add)+geometry(base)
    f.rename(out)
print(out,pages(out),sha(out))
