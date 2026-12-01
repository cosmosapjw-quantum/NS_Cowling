"""Local, GPL-separated RNSID observer and compile-time grid control.
Only source preparation is distributed; source itself is not vendored.
"""
import argparse,hashlib,re,shutil
from pathlib import Path
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def prepare(src,out,ns,nm):
    src=Path(src);out=Path(out);assert not out.exists()
    shutil.copytree(src,out)
    c=out/"include/consts.h";s=c.read_text()
    for key,n in (("MDIV",nm),("SDIV",ns)):
        # Replace ONLY active exact default definitions (not commented examples).
        old=f"#define {key} "+("301" if key=="MDIV" else "601")
        # There may be a commented old setting; use exact active context at maximum.
        anchor=s.index("/* MAXIMUM RESOLUTION")
        i=s.index(old,anchor)
        s=s[:i]+s[i:].replace(old,f"#define {key} {n}",1)
    c.write_text(s)
    p=out/"RNS.c";s=p.read_text()
    marker="    /* RETURN OMEGA AND R_E VALUES */"
    assert s.count(marker)==1
    hook=r'''
    /* G22 output-only observer in native K=100 mass units. */
    printf("G22ID_META %d %d %d %.17g %.17g %s %.17g\n",
           SDIV,MDIV,RNS_lmax,(double)SMAX,accuracy,rotation_type,A_diff);
    printf("G22ID_GLOBAL %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
           e_center,h_center,r_ratio,r_e,R_e,Mass,Mass_0,J,Omega,Omega_K,Omega_e,T/W);
    for(int si22=1;si22<=SDIV;si22++)
      for(int mi22=1;mi22<=MDIV;mi22++)
        printf("G22ID_GRID %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
               s_gp[si22],mu[mi22],rho[si22][mi22],gama[si22][mi22],alpha[si22][mi22],omega[si22][mi22],
               energy[si22][mi22],pressure[si22][mi22],enthalpy[si22][mi22],velocity_sq[si22][mi22],
               strcmp(rotation_type,"uniform")==0?Omega:Omega_diff[si22][mi22]);
    printf("G22ID_END\n");

'''
    p.write_text(s.replace(marker,hook+marker))
    print("RNSID observer",ns,nm,sha(src/"RNS.c"),sha(p),sha(c))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("source");p.add_argument("output");p.add_argument("ns",type=int);p.add_argument("nm",type=int)
    a=p.parse_args();prepare(a.source,a.output,a.ns,a.nm)
