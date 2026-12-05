"""Join the pinned BU evolution tables, background manifests and independent waveform.

Run from the repository root. Source inputs are read-only; MuPDF reconstructs
the PDF vectors and Poppler extracts the tabulated full-GR IVP frequencies.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
from xml.etree import ElementTree

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.signal import find_peaks
from scipy.signal.windows import hann


KK = "546051db44210bde5c21fa6fbcd4d53e9de579bf938181c292be5a6744c5ef1e"
ROXAS = "522bee9f152d69e1ea1815e75567fb5a18c34dcf062603ce3e8d1af3e3aa238f"
C = 299792458.0
G = 6.67430e-11


def verify(path, digest):
    actual = hashlib.sha256(path.read_bytes()).hexdigest()
    if actual != digest:
        raise ValueError(f"{path}: expected {digest}, found {actual}")


def read_tables(pdf):
    text = subprocess.check_output(
        ["pdftotext", "-f", "9", "-l", "9", "-layout", str(pdf), "-"],
        text=True)
    # Match the row at the right edge of the two-column page. Table VII
    # reports the inertial-frame frequencies in the authors' m convention.
    pattern = r"\b(BU(?:[0-9]+a?|K))\s+([0-9.]+)\s+([−0-9.]+)\s+([0-9.]+)\s*$"
    results = {}
    for model, axis, counter, co in re.findall(pattern, text, re.M):
        results[model] = (float(axis), 1000*float(counter.replace("−","-")), 1000*float(co))
    if len(results) != 12:
        raise ValueError("Expected twelve BU models in Table VII")
    return results


def get_timeseries(pdf):
    trace = subprocess.check_output(["mutool","draw","-q","-F","trace","-o","-",str(pdf),"15"])
    paths = list(ElementTree.fromstring(trace).iter("stroke_path"))
    # The upper drawing shows a stellar coordinate grid. The lower panel
    # has one continuous waveform and six time / nine amplitude ticks.
    waveform, = [p for p in paths if len(p) > 7000]
    same = [p for p in paths if p.attrib["transform"] == waveform.attrib["transform"]]
    xtick, = [p for p in same if len(p)==12]
    ytick, = [p for p in same if len(p)==18]
    def ticks(path, axis):
        return np.array([float(el.attrib[axis]) for el in path if el.tag=="moveto"])
    x_ticks, y_ticks = ticks(xtick,"x"), ticks(ytick,"y")
    time_map = np.polyfit(x_ticks, np.arange(6)*.005, 1)
    amplitude_map = np.polyfit(y_ticks, np.arange(-20,61,10), 1)
    x,y = np.array([[float(v.attrib[k]) for k in ("x","y")] for v in waveform]).T
    t, amplitude = np.polyval(time_map,x), np.polyval(amplitude_map,y)
    if not np.all(np.diff(t)>0) or not .0249 < np.ptp(t) < .0251:
        raise ValueError("Waveform time calibration failed")
    return t, amplitude


def four_peaks(t, amp, lo, hi):
    use = (t >= lo) & (t <= hi)
    uniform = np.linspace(t[use][0],t[use][-1],use.sum())
    y = np.interp(uniform,t,amp)
    win = hann(len(y))
    y = win*(y - np.average(y,weights=win))
    dt = uniform[1]-uniform[0]
    # Rank local maxima inside a single broad band before using mode labels.
    amplitude = np.abs(np.fft.rfft(y,65536))
    frequency = np.fft.rfftfreq(65536,dt)
    indices, _ = find_peaks(amplitude)
    indices = indices[(frequency[indices]>=200)&(frequency[indices]<=2500)]
    indices = indices[np.argsort(amplitude[indices])[-4:]]
    h = frequency[1]
    def negative_power(freq):
        return -abs(np.exp(-2j*np.pi*freq*uniform)@y)**2
    peaks = sorted(float(minimize_scalar(negative_power,
                   bounds=(frequency[i]-h,frequency[i]+h), method="bounded").x) for i in indices)
    return dict(interval_ms=[lo*1000,hi*1000], rayleigh_Hz=1/np.ptp(uniform), peaks_Hz=peaks)


def analyze(kk, roxas, packets):
    verify(kk, KK)
    verify(roxas, ROXAS)
    tab = read_tables(kk)
    index = json.loads(Path("artifacts/full_gr/G22/background_handoff.json").read_text())
    local = {}
    for name in ("BU0","BU4","BU8"):
        ident = f"id_{name}_401"
        locked, = (p for p in index["packets"] if p["model_id"]==ident)
        manifest = packets / locked["manifest"]
        verify(manifest,locked["manifest_sha256"])
        verify(packets/locked["packet"],locked["packet_sha256"])
        data = json.loads(manifest.read_text())
        g = data["globals"]
        ratio, counter, co = tab[name]
        if data["law"] != "uniform" or abs(ratio-g["axis_ratio"]) > 1e-12:
            raise ValueError("Benchmark selected the wrong background")
        L = data["length_unit_km"]*1000
        spin = g["Omega"] * C/(2*np.pi*L)
        ec = data["rho0_c"] + data["K"]*data["rho0_c"]**2
        rho_g_cm3 = ec*C**2/(G*L**2)*1e-3
        local[name] = dict(id=ident, packet_sha256=locked["packet_sha256"],
             manifest_sha256=locked["manifest_sha256"], ratio=ratio, spin_Hz=spin,
             mass_Msolar=g["M"], circumferential_R_km=g["Re"]*L/1000,
             central_h=data["central_h"], central_energy_over_c2_g_cm3=rho_g_cm3,
             KK20_published_energy_over_c2_g_cm3=0.891e15,
             literature_signed_counter_co_Hz=[counter,co],
             repo_m_plus2_inertial_Hz=[-counter,co],
             repo_m_plus2_corotating_Hz=[-counter-2*spin,co-2*spin])
    t,y = get_timeseries(roxas)
    windows = [four_peaks(t,y,lo,hi) for lo,hi in [(0,.025),(.002,.025),(.004,.025),(0,.021)]]
    cfc = np.array([451.,1322.,1715.,2153.])  # Table 2; the two m=0 values are from 2D.
    fullgr = np.array(local["BU4"]["literature_signed_counter_co_Hz"])
    f = np.array(windows[0]["peaks_Hz"])
    return dict(sources={"KK20_arxiv_2008_04127v2_sha256":KK,
                         "SN24_arxiv_2410_16764v1_sha256":ROXAS},
          convention="exp(i m phi - i omega t), fixed m=+2; inertial frequency shifts by -m Omega to the corotating frame",
          G22_models=local, BU8_counter_KK20_TableVI_Hz=dict(grid_3120x50=-104.4,finest_3900x62=-103.0,extrapolated=-102.1),
          waveform=dict(model="ROXAS BU4 xCFC quadrupole approximation",samples=len(t),
             first_last_ms=(1000*t[[0,-1]]).tolist(),amplitude_range_cm=[float(y.min()),float(y.max())],
             peaks_order=["counter_quadrupole","quasi_radial_F","axisymmetric_quadrupole","co_quadrupole"],
             windows=windows,source_CFC_table_Hz=cfc.tolist(),
             full_window_minus_CFC_table_Hz=(f-cfc).tolist(),
             full_window_m_abs_2_minus_full_GR_TableVII_Hz=(f[[0,3]]-fullgr).tolist(),
             BU4_ROXAS_hc=0.227823853,BU4_ROXAS_spin_Hz=673,BU4_ROXAS_mass_Msolar=1.542,
             BU4_ROXAS_circumferential_R_km=15.90))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("kk","roxas","packets","output"):
        parser.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(analyze(args.kk,args.roxas,args.packets),indent=2,allow_nan=False)+"\n")
