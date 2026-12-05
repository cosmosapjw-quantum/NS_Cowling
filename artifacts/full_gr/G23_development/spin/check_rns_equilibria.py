"""Independent 2D equilibrium check on the G21 n=1 central densities.

Reads both existing frozen G22 RNS binary members from the archive given as argv[1].
Each original rns output is hashed while retaining only global data.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tarfile
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
HASHES = {
    "rns_101_51": "71b34a508e515a59f5cab7708b940e6c03064ed4f4013e542bab8970f6639280",
    "rns_401_201": "c724a57ababb14cbcb3cf507a58a92ab9c68be542b79d95c2b1f0613e4aee618",
}


def original(exe, h, ratio):
    rho = .5 * math.expm1(h)
    command = [str(exe),"-q","poly","-N","1","-e",str(rho+rho*rho),
               "-r",str(ratio),"-t","model","-a","1e-10","-d","1","-p","91"]
    cp = subprocess.run(command, cwd=exe.parent,capture_output=True,check=True,timeout=120)
    lines = cp.stdout.splitlines()
    globals_ = [line for line in lines if line.startswith(b"G22_GLOBAL ")]
    if len(globals_) != 1 or lines.count(b"G22_END") != 1:
        raise ValueError("incomplete original equilibrium output")
    values = list(map(float,globals_[0].split()[1:]))
    return dict(h=values[1],ratio=values[2],R=values[4],M=values[5],Mb=values[6],
                J=values[7],omega=values[8],output_sha256=hashlib.sha256(cp.stdout).hexdigest())


def main(archive):
    data = json.loads((HERE/"sequence_response.json").read_text())
    matrix = json.loads((HERE.parents[3]/"specs/full_gr/rotating_mode_matrix.json").read_text())
    length_km = math.sqrt(matrix["model"]["K_km2"])
    rows = []
    secants = []
    with tarfile.open(archive) as tar, TemporaryDirectory(dir=HERE) as tmp:
        for name,wanted in HASHES.items():
            member = tar.extractfile("build/"+name).read()
            if hashlib.sha256(member).hexdigest() != wanted:
                raise ValueError("original binary identity mismatch")
            exe = Path(tmp)/name
            exe.write_bytes(member)
            exe.chmod(0o700)
            for model in data["models"]:
                b = model["background"]
                h, R = b["h"], b["radius_km"]/length_km
                sphere = original(exe,h,1.)
                previous = None
                for ratio in (.995,.9975,.99875):
                    rot = original(exe,h,ratio)
                    alpha2 = (rot["omega"]*R)**2
                    slope = (rot["Mb"]-sphere["Mb"]) * length_km/alpha2
                    first_law = ((rot["M"]-sphere["M"])-.5*rot["omega"]*rot["J"])*length_km
                    ref = b["volume_baryon_coefficients_km"][-1]
                    rows.append(dict(provider=name,binary_sha256=wanted,
                        compactness=b["compactness"],sphere=sphere,rot=rot,eta=alpha2/b["compactness"],
                        dMb_per_alpha2_km=slope,relative_to_Hartle=slope/ref-1,
                        first_law_secant_relative=first_law/(alpha2*b["mu_infinity"]*slope)-1))
                    if previous is not None:
                        prev_rot, prev_a2 = previous
                        secant = length_km*(prev_rot["Mb"]-rot["Mb"])/(prev_a2-alpha2)
                        secants.append(dict(provider=name, compactness=b["compactness"],
                            axis_ratios=[prev_rot["ratio"],ratio], dMb_per_alpha2_km=secant,
                            relative_to_Hartle=secant/ref-1))
                    previous = (rot, alpha2)
                    print(name,b["compactness"],ratio,rows[-1]["eta"],slope/ref-1,flush=True)
    result=dict(archive=Path(archive).name, model_scaling="K_RNS=1; length in sqrt(K_G21)",rows=rows,rotating_pair_secants=secants)
    (HERE/"rns_equilibria.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("archive",type=Path)
    main(parser.parse_args().archive)
