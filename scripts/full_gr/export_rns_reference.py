"""Create an output-only instrumented RNS v1.1d source in LOCAL scratch.
No third-party code distributed here. Source identity and exact insertion
sites are checked; solver arithmetic is unmodified. Optional outer boundary
variation is a separately recorded compile-time control.
"""
import argparse,hashlib
from pathlib import Path
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def prepare(src,out,smax):
    src=Path(src);out=Path(out)
    s=src.read_text()
    marker='  switch(print_option) {'
    assert s.count(marker)==1
    injection=r'''
  /* G22 output-only observer: dimensionless K=1 polytrope. */
  if(print_option==91) {
    if(strcmp(eos_type,"poly")!=0 || n_P!=1.0 || a_check!=0) {
      fprintf(stderr,"G22 unsupported or diverged source\n");
      exit(2);
    }
    printf("G22_META %d %d %d %.17g %.17g %d\n",SDIV,MDIV,LMAX,(double)SMAX,accuracy,a_check);
    printf("G22_GLOBAL %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
        e_center,h_center,r_ratio,r_e,R_e,Mass,Mass_0,J,Omega,Omega_K,mass_quadrupole,T/W,grv2_new,grv3);
    for(s=1;s<=SDIV;s++)
      for(m=1;m<=MDIV;m++)
        printf("G22_GRID %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
               s_gp[s],mu[m],rho[s][m],gama[s][m],alpha[s][m],omega[s][m],energy[s][m],pressure[s][m],enthalpy[s][m],velocity_sq[s][m]);
    printf("G22_END\n");
    return;
  }

'''
    # Python read_text newline translation, use actual source byte hash.
    if smax!=.9999:
        marker2='#define SMAX 0.9999'
        assert s.count(marker2)==1
        s=s.replace(marker2,f'#define SMAX {smax:.17g}')
    s=s.replace(marker,injection+marker)
    out.write_text(s)
    return dict(original_sha256=sha(src),instrumented_sha256=sha(out),smax=smax)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("source");p.add_argument("output");p.add_argument("--smax",type=float,default=.9999);a=p.parse_args()
    print(prepare(a.source,a.output,a.smax))
