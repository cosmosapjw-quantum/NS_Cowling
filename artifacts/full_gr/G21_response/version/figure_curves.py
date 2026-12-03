"""Read the five fixed-frequency curves directly from Chirenti & Jasiulek Fig. 1."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from PIL import Image
from scipy.interpolate import PchipInterpolator

from matched_volume import C_KM_S, R_KM

PDF_SHA = "ad68c0384f431cb9388d67f4d7050af749a266d83b5def41c1d1abc1fb0f7ad7"
COLORS = ((94,129,181), (225,156,36), (143,177,49), (236,98,53), (135,120,179))


def centers(mask):
    idx = np.flatnonzero(mask)
    return np.array([np.mean(g) for g in np.split(idx,np.flatnonzero(np.diff(idx)>1)+1) if len(g)])


def extract(pdf, groups):
    if hashlib.sha256(pdf.read_bytes()).hexdigest()!=PDF_SHA:
        raise ValueError("expected arXiv:1711.05214v2")
    with TemporaryDirectory() as tmp:
        prefix=Path(tmp)/"page"
        subprocess.run(["pdfimages","-f","3","-l","3","-png",pdf,prefix],check=True)
        pages=[p for p in prefix.parent.glob("page-*.png") if Image.open(p).size==(1500,952)]
        if len(pages)!=1: raise ValueError("unexpected Figure 1 image")
        image=np.array(Image.open(pages[0]))
    axis=np.all(image==102,axis=2)
    xmarks=centers(axis[15])[1:-1]
    ymarks=centers(axis[:,171])[1:-1]
    px=np.polyfit(xmarks,np.arange(5)*.02+.12,1)
    py=np.polyfit(ymarks,.65-np.arange(4)*.05,1)
    if max(abs(np.polyval(px,xmarks)-(.12+np.arange(5)*.02)))>abs(px[0]):
        raise ValueError("horizontal calibration")
    if max(abs(np.polyval(py,ymarks)-(.65-np.arange(4)*.05)))>abs(py[0]):
        raise ValueError("vertical calibration")
    first_markers=[]
    for f,color in zip((100,200,300,400,500),COLORS):
        mask=np.all(image==color,axis=2)
        discs=centers(np.sum(mask,axis=0)>=19)
        if not len(discs): raise ValueError("missing first marker")
        x=discs[0]
        y=np.median(np.flatnonzero(mask[:,round(x)]))
        first_markers.append(dict(f_Hz=f,Q=float(np.polyval(px,x)),kappa=float(np.polyval(py,y))))
    output=[]
    for group in (g for g in groups if g["ns"]==201):
        q=group["target_C"]
        target_x=(q-px[1])/px[0]
        measured=[]
        for f,color in zip((100,200,300,400,500),COLORS):
            mask=np.all(image==color,axis=2)
            # Marker discs are thick and can overlap at low spin; fit the adjacent curve.
            side=[]
            for x in range(round(target_x)-30,round(target_x)+31):
                y=np.flatnonzero(mask[:,x])
                if 3<=len(y)<=9 and y[-1]-y[0]<10:
                    side.append((x,float(np.median(y))))
            xy=np.array(side)
            if len(xy)<15 or xy[0,0]>target_x or xy[-1,0]<target_x:
                raise ValueError((f,q,"curve bracketing"))
            line=np.polyfit(xy[:,0]-target_x,xy[:,1],1)
            ref=np.polyval(py,line[1])
            rods=[(r["f_Hz"],r["modes"][-1]["kappa"]) for r in group["rows"]]
            freq,kappa=np.array(sorted(rods)).T
            num=float(PchipInterpolator(freq**2,kappa,extrapolate=False)(f*f))
            measured.append(dict(f_Hz=f,figure_k=float(ref),computed_k=num,
                                 signed_relative=float(num/ref-1),
                                 linear_vs_pchip_k=float(np.interp(f*f,freq**2,kappa)-num),
                                 pixels=len(xy),rms_of_curve_fit_px=float(
                                     np.std(np.polyval(line,xy[:,0]-target_x)-xy[:,1]))))
        e=(2*np.pi*R_KM*np.arange(100,501,100)/C_KM_S)**2/q
        fig_a,fig_b=np.polynomial.polynomial.polyfit(e,[r["figure_k"] for r in measured],1)
        output.append(dict(C=q,radius=group["radius"],h0=group["h0"],figure_k2=float(.75*fig_b),
                           caption_k2=group["JC18_k2"],figure_k0=float(fig_a),frequencies=measured))
    return dict(pdf_sha256=PDF_SHA,source="arXiv:1711.05214v2 Fig. 1",
                ticks_x_px=xmarks.tolist(),ticks_y_px=ymarks.tolist(),Q_per_pixel=px[0],
                kappa_per_pixel=abs(py[0]),first_marker_by_frequency=first_markers,comparisons=output)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    for arg in ("pdf","matched","output"): cli.add_argument(arg,type=Path)
    args=cli.parse_args()
    result=extract(args.pdf,json.loads(args.matched.read_text()))
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
