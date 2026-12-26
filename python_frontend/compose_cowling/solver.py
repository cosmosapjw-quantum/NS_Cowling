"""Python orchestration for the native Fortran TOV and Cowling executables."""
from __future__ import annotations
import math
import csv,hashlib,json,shutil,subprocess,tempfile
from pathlib import Path
import numpy as np
from compose_eos import EOSData,write_compose
from compose_eos.api import normalize_artifact
from compose_eos.artifact import (artifact, atomic_json, build_key, python_identity, run_checked,
                                  sha256, source_hashes, upstream_key)
from compose_eos.native import NativeExecutionError,project_root


def _compile_solver():
    from compose_eos.native import ensure_native
    build=ensure_native("solver")
    return build/"case_driver", build/"cell_solve"



def _v5_source_paths():
    """Resolve the exact source list recorded by the v5 release manifest."""
    root=project_root()
    source=root/'oscillation_source'
    manifest=root/'oscillation_release_v1'/'workflow'/'compile_manifest.json'
    data=json.loads(manifest.read_text())
    marker='Neutron_Star_Oscillations/'
    if data.get('modules')!=35 or len(data.get('sources',[]))!=35:
        raise NativeExecutionError("Unexpected v5 compile-manifest module/source count")
    if len(set(data['sources']))!=35:
        raise NativeExecutionError("Duplicate source path in v5 compile manifest")
    paths=[]
    for item in data['sources']:
        if marker not in item:
            raise NativeExecutionError(f"Unexpected v5 source-manifest entry: {item}")
        rel=item.split(marker,1)[1]
        path=source/rel
        if not path.is_file():
            raise NativeExecutionError(f"Frozen v5 source is missing: {path}")
        paths.append(path)
    app=source/'calculation'/'app'/'cell_solve.f90'
    if not app.is_file():
        raise NativeExecutionError(f"Frozen v5 application is missing: {app}")
    return source,manifest,paths,app


def _compile_v5_cell_solve():
    """Compile the v5 calculation/methods/support source family, not solutions/."""
    source,manifest,paths,app=_v5_source_paths()
    digest=hashlib.sha256()
    digest.update(manifest.read_bytes())
    for path in [*paths,app]:
        digest.update(path.relative_to(source).as_posix().encode())
        digest.update(path.read_bytes())
    key=digest.hexdigest()[:24]
    build=Path.home()/'.cache'/'compose_eos_fortran'/'v5-release'/key
    executable=build/'cell_solve'
    if executable.is_file():
        return executable,key
    fc=shutil.which('gfortran')
    if not fc:
        raise NativeExecutionError("gfortran is required for the frozen v5 backend")
    mod=build/'mod';obj=build/'obj'
    mod.mkdir(parents=True,exist_ok=True);obj.mkdir(exist_ok=True)
    flags=['-std=f2018','-O2','-ffree-line-length-none','-fimplicit-none']
    objects=[]
    for i,path in enumerate(paths):
        target=obj/f"{i:02d}_{path.stem}.o"
        result=subprocess.run([fc,*flags,'-J',str(mod),'-I',str(mod),'-c',str(path),'-o',str(target)],
                              capture_output=True,text=True)
        if result.returncode:
            raise NativeExecutionError(f"v5 module compile failed at {path}:\n{result.stderr}")
        objects.append(str(target))
    appobj=obj/'cell_solve_app.o'
    result=subprocess.run([fc,*flags,'-J',str(mod),'-I',str(mod),'-c',str(app),'-o',str(appobj)],
                          capture_output=True,text=True)
    if result.returncode:
        raise NativeExecutionError(f"v5 cell_solve application compile failed:\n{result.stderr}")
    result=subprocess.run([fc,*objects,str(appobj),'-o',str(executable)],capture_output=True,text=True)
    if result.returncode:
        raise NativeExecutionError(f"v5 cell_solve link failed:\n{result.stderr}")
    return executable,key


def _run_v5_cell_solve(eos,pc_pa,*,task,target_mass_kg=0.0,pc_bracket_pa=None,
                       frequency_hz=2500.0,frequency_lo_hz=(2000.0,6500.0),
                       frequency_hi_hz=(3000.0,8000.0),p_cut_pa=None,
                       r0_m=10.0,r_limit_m=1e8,rtol=1e-9,mode_rtol=1e-9,
                       step_cap=0.05,mass_rtol=1e-10,residual_tol=1e-6,
                       match_index=72,center_order=2,background_output_path=None):
    executable,build_key=_compile_v5_cell_solve()
    if task not in ('star','shot','spectrum'):
        raise ValueError("v5 task must be star, shot or spectrum")
    values=[pc_pa,target_mass_kg,frequency_hz,r0_m,r_limit_m,rtol,mode_rtol,step_cap,mass_rtol,residual_tol]
    if not np.all(np.isfinite(values)) or pc_pa<=0 or r0_m<=0 or r_limit_m<=r0_m:
        raise ValueError("v5 input pressure/radius/tolerance must be finite and admissible")
    if min(rtol,mode_rtol,step_cap,mass_rtol,residual_tol)<=0:
        raise ValueError("v5 tolerances must be positive")
    if center_order not in (0,2):
        raise ValueError("center_order must be 0 or 2")
    if p_cut_pa is None:
        p_cut_pa=_surface_pressure(eos)
    if not np.isfinite(p_cut_pa) or p_cut_pa<=0 or pc_pa<=p_cut_pa:
        raise ValueError("require finite 0 < surface pressure cutoff < central pressure")
    if pc_bracket_pa is None:
        pc_lo_pa,pc_hi_pa=0.65*pc_pa,1.45*pc_pa
    else:
        if len(pc_bracket_pa)!=2:
            raise ValueError("pc_bracket_pa must have two entries")
        pc_lo_pa,pc_hi_pa=map(float,pc_bracket_pa)
        if not np.all(np.isfinite([pc_lo_pa,pc_hi_pa])) or pc_lo_pa<=0 or pc_hi_pa<=pc_lo_pa:
            raise ValueError("invalid explicit central-pressure bracket")
    lo=list(map(float,frequency_lo_hz));hi=list(map(float,frequency_hi_hz))
    if len(lo)!=2 or len(hi)!=2 or not np.all(np.isfinite(lo+hi)):
        raise ValueError("frequency brackets must be two finite values for f and p1")
    with tempfile.TemporaryDirectory(prefix='v5-cell-solve-') as td0:
        td=Path(td0);table=_normalised_file(eos,td)
        prefix=td/'v5_result';nml=td/'v5_request.nml'
        nml.write_text(
            "&precision\n"
            f" table_path='{table}'\n task='{task}'\n method='dopri'\n shooting='matched'\n"
            f" match_index={int(match_index)}\n split_index=69\n alpha=0.0\n"
            f" pc_pa={float(pc_pa):.17e}\n p_cut_pa={float(p_cut_pa):.17e}\n"
            f" r0_m={float(r0_m):.17e}\n r_limit_m={float(r_limit_m):.17e}\n"
            f" target_mass_kg={float(target_mass_kg):.17e}\n"
            f" pc_lo_pa={pc_lo_pa:.17e}\n pc_hi_pa={pc_hi_pa:.17e}\n"
            f" rtol={float(rtol):.17e}\n mode_rtol={float(mode_rtol):.17e}\n"
            f" step_cap={float(step_cap):.17e}\n mass_rtol={float(mass_rtol):.17e}\n"
            f" frequency_lo={lo[0]:.17e},{lo[1]:.17e}\n"
            f" frequency_hi={hi[0]:.17e},{hi[1]:.17e}\n"
            f" frequency_hz={float(frequency_hz):.17e}\n"
            " root_atol_hz=1.0e-8\n"
            f" residual_tol={float(residual_tol):.17e}\n nmode=2\n center_order={center_order}\n/\n"
        )
        run=subprocess.run([str(executable),str(nml),str(prefix)],capture_output=True,text=True)
        result_path=prefix.with_suffix('.json')
        if not result_path.is_file():
            raise NativeExecutionError(f"v5 cell_solve produced no JSON: {run.stdout}\n{run.stderr}")
        result=json.loads(result_path.read_text())
        if run.returncode or result.get('status')!='ok':
            raise NativeExecutionError(f"v5 cell_solve {task} failed: {result}; {run.stderr}")
        result['backend']='v5_release_calculation_methods_support'
        result['backend_build_key']=build_key
        result['center_order']=center_order
        result['r_limit_m']=float(r_limit_m)
        if background_output_path is not None:
            if task != 'star':
                raise ValueError("background export is available only for TOV task='star'")
            source_profile=Path(str(prefix)+'_background.csv')
            if not source_profile.is_file():
                raise NativeExecutionError("v5 TOV run did not emit its requested background profile")
            destination=Path(background_output_path)
            if destination.exists():
                raise FileExistsError(destination)
            destination.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(source_profile,destination)
            with destination.open(newline='') as stream:
                reader=csv.DictReader(stream)
                expected=('cell','t','r_m','m_kg','p_pa','energy_j_m3','chi','nu','w_over_r3','v_over_r2')
                if tuple(reader.fieldnames or ()) != expected:
                    raise NativeExecutionError("v5 background profile has an unexpected schema")
                profile_rows=list(reader)
            if len(profile_rows)<2:
                raise NativeExecutionError("v5 background profile has fewer than two rows")
            profile_sha=hashlib.sha256(destination.read_bytes()).hexdigest()
            result['background_profile']={
                'path':str(destination),
                'sha256':profile_sha,
                'row_count':len(profile_rows),
                'columns':list(expected),
            }
        if task=='spectrum':
            nodes={}
            for j,mode in ((1,'f'),(2,'p1')):
                nodes[mode]={}
                for region in ('inner','outer'):
                    profile=Path(str(prefix)+f'_mode{j}_{region}.csv')
                    nodes[mode][region]={
                        'W':_node_count(profile,'w_over_r3'),
                        'V':_node_count(profile,'v_over_r2')}
            result['node_counts']=nodes
        return result


def solve_v5_tov_star(eos:EOSData | str | Path,pc_pa:float,*,p_cut_pa:float|None=None,
                      r0_m:float=10.0,r_limit_m:float=1e8,rtol:float=1e-9,
                      step_cap:float=0.05,center_order:int=2,
                      background_output_path:str | Path | None=None)->dict:
    """TOV-only run using the exact frozen v5 source family and center expansion."""
    return _run_v5_cell_solve(eos,pc_pa,task='star',p_cut_pa=p_cut_pa,
        r0_m=r0_m,r_limit_m=r_limit_m,rtol=rtol,mode_rtol=rtol,
        step_cap=step_cap,center_order=center_order,
        background_output_path=background_output_path)


def solve_v5_cowling_shot(eos:EOSData | str | Path,pc_pa:float,frequency_hz:float,*,
                          p_cut_pa:float|None=None,r0_m:float=10.0,r_limit_m:float=1e8,
                          rtol:float=1e-9,mode_rtol:float=1e-9,step_cap:float=0.05,
                          match_index:int=72,center_order:int=2)->dict:
    """Return one matched Cowling determinant value at a fixed frequency."""
    return _run_v5_cell_solve(eos,pc_pa,task='shot',frequency_hz=frequency_hz,
        p_cut_pa=p_cut_pa,r0_m=r0_m,r_limit_m=r_limit_m,rtol=rtol,
        mode_rtol=mode_rtol,step_cap=step_cap,match_index=match_index,
        center_order=center_order)


def solve_v5_cowling_spectrum(eos:EOSData | str | Path,pc_pa:float,frequency_lo_hz,frequency_hi_hz,*,
                              target_mass_kg:float=2.644606257493485e30,p_cut_pa:float|None=None,
                              pc_bracket_pa:tuple[float,float]|None=None,match_index:int=72,
                              r0_m:float=10.0,r_limit_m:float=1e8,rtol:float=1e-9,
                              mode_rtol:float=1e-9,step_cap:float=0.05,
                              mass_rtol:float=1e-10,residual_tol:float=1e-6,
                              center_order:int=2)->dict:
    """Fresh Cowling roots from the exact v5 source family and center expansion."""
    return _run_v5_cell_solve(eos,pc_pa,task='spectrum',target_mass_kg=target_mass_kg,
        pc_bracket_pa=pc_bracket_pa,frequency_lo_hz=frequency_lo_hz,
        frequency_hi_hz=frequency_hi_hz,p_cut_pa=p_cut_pa,r0_m=r0_m,
        r_limit_m=r_limit_m,rtol=rtol,mode_rtol=mode_rtol,
        step_cap=step_cap,mass_rtol=mass_rtol,residual_tol=residual_tol,
        match_index=match_index,center_order=center_order)

def _normalised_file(eos:EOSData | str | Path,td:Path)->Path:
    if isinstance(eos,(str,Path)):
        path=Path(eos).expanduser().resolve()
        if not path.is_file():
            raise FileNotFoundError(path)
        return path
    compose=td/'compose';compose.mkdir()
    write_compose(compose,eos)
    return normalize_artifact(compose).path/'normalized.csv'


def _surface_pressure(eos:EOSData | str | Path)->float:
    if isinstance(eos,(str,Path)):
        with Path(eos).open(newline='') as stream:
            row=next(csv.DictReader(stream))
        if 'pressure_pa' in row:return float(row['pressure_pa'])
        if 'pressure_mev_fm3' in row:return float(row['pressure_mev_fm3'])*1.602176634e32
        raise ValueError('normalized EOS CSV has no recognized pressure column')
    return float(np.min(eos.p))*1.602176634e32


def _parse_tsv(path_text:str)->dict:
    rows=[x.split('\t') for x in path_text.splitlines() if x.strip()]
    if not rows:return {}
    result={}
    for row in rows[1:]:
        if len(row)!=3:continue
        key,kind,value=row
        if value in ('true','false'):result[key]=value=='true'
        elif kind in ('int','real'):
            try:result[key]=int(value) if kind=='int' else float(value)
            except ValueError:result[key]=value
        else:result[key]=value
    return result


def solve_tov_star(eos:EOSData | str | Path,pc_pa:float,*,p_cut_pa:float|None=None,rtol:float=1e-8,
                   max_steps:int=30000,emit_profile:bool=False)->dict:
    case_driver,_=_compile_solver()
    with tempfile.TemporaryDirectory(prefix='compose-tov-') as td0:
        table=_normalised_file(eos,Path(td0))
        if p_cut_pa is None:p_cut_pa=_surface_pressure(eos)
        inputs={"pc_pa":float(pc_pa),"p_cut_pa":float(p_cut_pa),"rtol":float(rtol),
                "max_steps":int(max_steps),"emit_profile":bool(emit_profile),"seed":None,
                "r0_m":1.0,"r_limit_m":1e6,"atol_r_m":1e-6,"atol_mass_kg":1e14,
                "atol_nu":1e-12,"dq_initial":1e-5,"dq_min":1e-16,"dq_max":0.2,"nu_start":0.0}
        root=project_root()
        def spec():
            return {"table":sha256(table),"upstream":upstream_key(table),"executable":sha256(case_driver),
                    "sources":source_hashes(root,["python_frontend/compose_cowling","python_frontend/compose_eos"]),
                    "compiler":build_key(case_driver),"units":"SI","options":inputs,"python":python_identity()}
        def build(d):
            nml=d/"request.nml"
            opts={k:v for k,v in inputs.items() if k!="seed"}
            nml.write_text("&request request_token='python-frontend' /\n&parameters\n"+
                           " table_path="+_nml_value(str(table))+",\n"+",\n".join(k+"="+_nml_value(v) for k,v in opts.items())+"\n/\n")
            run=run_checked([case_driver,"real_table_star",nml],d)
            result=_parse_tsv(run.stdout)
            if result.get("status")!="ok":raise NativeExecutionError("TOV result failed")
            result["backend"]="Fortran";atomic_json(d/"result.json",result)
        def validate(d):
            result=json.loads((d/"result.json").read_text())
            if result["status"]!="ok" or not all(math.isfinite(result[x]) and result[x]>0 for x in ("radius_m","mass_kg")):
                raise ValueError("Invalid cached TOV result")
        try:
            a=artifact("tov-case",spec,build,validate,root=root)
        except NativeExecutionError:
            raise
        except (RuntimeError, ValueError) as exc:
            raise NativeExecutionError(f"TOV Fortran solve failed: {exc}") from exc
        return json.loads((a.path/"result.json").read_text())


def solve_cowling_tov_star(eos:EOSData | str | Path,pc_pa:float,*,p_cut_pa:float|None=None,
                           r0_m:float=10.0,r_limit_m:float=1e8,rtol:float=1e-9,
                           step_cap:float=0.05)->dict:
    """TOV-only background using the exact cell_solve backend of Cowling spectra.

    This is the comparison-preserving backend for the historical spectrum cohort.
    The general real_table_star case_driver API remains available independently.
    """
    if not np.all(np.isfinite([pc_pa,r0_m,r_limit_m,rtol,step_cap])) or pc_pa<=0:
        raise ValueError("Pc, radii, tolerances and step cap must be finite; Pc must be positive")
    if r0_m<=0 or r_limit_m<=r0_m or rtol<=0 or step_cap<=0:
        raise ValueError("require 0 < r0_m < r_limit_m and positive tolerances")
    with tempfile.TemporaryDirectory(prefix='compose-cell-tov-') as td0:
        td=Path(td0);table=_normalised_file(eos,td)
        if p_cut_pa is None:p_cut_pa=_surface_pressure(eos)
        if not np.isfinite(p_cut_pa) or p_cut_pa<=0 or pc_pa<=p_cut_pa:
            raise ValueError("require finite 0 < surface cutoff < central pressure")
        opts=dict(pc_pa=pc_pa,p_cut_pa=p_cut_pa,r0_m=r0_m,r_limit_m=r_limit_m,
                  target_mass_kg=0.,rtol=rtol,step_cap=step_cap,mass_rtol=1e-10)
        result=_cell_result(table,"star",opts)
        result["backend"]="Fortran cell_solve task=star"
        return result


def _cell_result(table,task,options):
    try:
        # Custom brackets can select overtones. Record their node counts.
        item=cell_artifact(table,task,options,require_f_p1=False)
        return json.loads((item.path/"result.json").read_text())
    except NativeExecutionError:
        raise
    except (ValueError,RuntimeError) as exc:
        raise NativeExecutionError(f"cell_solve {task} failed: {exc}") from exc


def solve_tov_sequence(eos:EOSData | str | Path,central_pressures_pa,**kwargs)->list[dict]:
    # Python orchestrates the scan; each stellar integration and EOS query is Fortran.
    return [solve_tov_star(eos,float(pc),**kwargs) for pc in central_pressures_pa]


def _node_count(path:Path,column:str)->int|None:
    if not path.exists():return None
    import csv
    with path.open(newline='') as stream:rows=list(csv.DictReader(stream))
    if len(rows)<2:return 0
    values=np.asarray([float(row[column]) for row in rows])
    values=values[values!=0]
    return int(np.count_nonzero(values[1:]*values[:-1]<0))


CELL_DEFAULTS={"method":"dopri","shooting":"matched","match_index":72,"split_index":69,
    "alpha":0.0,"r_limit_m":1e6,"pc_pa":1.5e34,"p_cut_pa":1e20,"r0_m":1.0,
    "target_mass_kg":2.644606257493485e30,"pc_lo_pa":1.2e34,"pc_hi_pa":1.8e34,
    "rtol":1e-10,"mode_rtol":1e-10,"step_cap":0.05,"mass_rtol":1e-12,
    "frequency_lo":[2000.0,6500.0],"frequency_hi":[3000.0,8000.0],"frequency_hz":2500.0,
    "root_atol_hz":1e-11,"residual_tol":1e-8,"nmode":2,"emit_mode_profiles":True}
BG_KEYS=("method","split_index","alpha","pc_pa","p_cut_pa","r0_m","r_limit_m","target_mass_kg",
         "pc_lo_pa","pc_hi_pa","rtol","step_cap","mass_rtol")

def effective_options(options):
    unknown=set(options)-set(CELL_DEFAULTS)
    if unknown:raise ValueError("Unsupported native options: "+str(unknown))
    out={}
    for k,default in CELL_DEFAULTS.items():
        v=options.get(k,default)
        if isinstance(default,bool):
            if not isinstance(v,bool):raise ValueError(k)
        elif isinstance(default,list):
            v=list(map(float,v))
            if len(v)!=2 or not all(map(math.isfinite,v)):raise ValueError(k)
        elif isinstance(default,int):
            if isinstance(v,bool) or int(v)!=v:raise ValueError(k)
            v=int(v)
        elif isinstance(default,float):
            v=float(v)
            if not math.isfinite(v):raise ValueError(k)
        elif not isinstance(v,str):raise ValueError(k)
        out[k]=v
    if out["method"] not in ("dopri","rk4") or out["shooting"] not in ("matched","outward"):raise ValueError("Unknown numerical method")
    return out

def _nml_value(v):
    if isinstance(v,str):
        if len(v.encode())>2048 or any(c in v for c in ("\n","\r","\x00")):raise ValueError("Unsafe namelist string")
        return "'"+v.replace("'", "''")+"'"
    if isinstance(v,bool):return ".true." if v else ".false."
    if isinstance(v,list):return ",".join(_nml_value(x) for x in v)
    if isinstance(v,int):return str(v)
    return format(float(v),".17e")

def _cell_request(d,exe,table,task,options,coeff=None,background=None):
    fields={"table_path":str(table),"table_tag":sha256(table),"task":task,**options}
    if coeff is not None: fields["coefficient_path"]=str(coeff)
    if background is not None: fields["background_path"]=str(background)
    request=d/"request.nml"
    request.write_text("&precision\n"+"\n".join(k+"="+_nml_value(v) for k,v in fields.items())+"\n/\n")
    run_checked([exe,request,d/"result"],d)
    if task!="coefficients":
        result=json.loads((d/"result.json").read_text())
        if result.get("status")!="ok":raise NativeExecutionError("Native cell calculation unsuccessful")
        if task=="spectrum" and options["shooting"]=="matched":
            nodes={}
            for j in range(1,options["nmode"]+1):
                mode=("f","p1")[j-1];nodes[mode]={}
                for region in ("inner","outer"):
                    path=d/f"result_mode{j}_{region}.csv"
                    nodes[mode][region]={"W":_node_count(path,"w_over_r3"),"V":_node_count(path,"v_over_r2")}
                    if None in nodes[mode][region].values():raise ValueError("Missing mode profile")
            result["node_counts"]=nodes
            result["node_identity_pass"]=all(
                sum(profile[component] for profile in regions.values())==j
                for j, regions in enumerate(nodes.values()) for component in ("W","V"))
        result["backend"]="Fortran"
        atomic_json(d/"result.json",result)

def _single_mode_options(options, order, bracket):
    if type(order) is not int or order < 0:
        raise ValueError("Expected a nonnegative integer radial order")
    if (not isinstance(bracket, (list, tuple)) or len(bracket) != 2 or
            any(type(x) not in (float, int) for x in bracket)):
        raise ValueError("Expected two frequencies in Hz")
    try:
        lo, hi = map(float, bracket)
    except OverflowError as exc:
        raise ValueError("Frequency overflows binary64") from exc
    if not 0 < lo < hi < math.inf:
        raise ValueError("Expected two positive finite increasing frequencies in Hz")
    if {"frequency_lo", "frequency_hi", "frequency_hz", "nmode"} & options.keys():
        raise ValueError("A single mode takes its bracket only from bracket_hz")
    opts = effective_options(options)
    if opts["shooting"] != "matched" or not opts["emit_mode_profiles"]:
        raise ValueError("Single-mode identification requires both matched profiles")
    # The native namelist has fixed-size arrays. Only the first slot is solved.
    return dict(opts, nmode=1, frequency_lo=[lo, lo], frequency_hi=[hi, hi])


def _direct_nodes(path, region):
    """Count crossings on each continuous radial leg, without sign products."""
    with path.open(newline="") as stream:
        header = next(csv.reader(stream))
        columns = tuple(header.index(k) for k in ("r_m", "m_kg", "p_pa", "w_over_r3", "v_over_r2"))
        trace = np.loadtxt(stream, delimiter=",", usecols=columns, ndmin=2)
    r, mass, pressure, w, v = trace.T
    # The last point of a cell can be repeated at the next cell's start.
    direction = 1 if region == "inner" else -1
    if (len(r) < 2 or not np.isfinite(trace).all() or np.any(r <= 0)
            or direction * (r[-1]-r[0]) <= 0 or np.any(direction * np.diff(r) < 0)):
        raise ValueError("Invalid mode profile or radial orientation")
    same_r = np.diff(r) == 0
    if np.any((trace[1:, -2:] != trace[:-1, -2:])[same_r]):
        raise ValueError("Inconsistent repeated profile point")
    counts = {}
    for name, values in (("W", w), ("V", v)):
        # r**3 and r**2 are positive. Scaled and physical nodes coincide.
        if values[-1] == 0 or values[0] == 0:
            raise ValueError("Ambiguous node at match or boundary")
        signs = np.signbit(values[values != 0])
        counts[name] = int(np.count_nonzero(signs[1:] != signs[:-1]))
    return counts, (r[-1], mass[-1], pressure[-1], w[-1], v[-1])


def _check_direct_mode(directory, result, opts, order):
    m = result["mode"]
    lo, hi = opts["frequency_lo"][0], opts["frequency_hi"][0]
    if (m["order"] != order or m["label"] != ("f" if order == 0 else f"p{order}")
            or m["input_bracket_hz"] != [lo, hi] or not lo <= m["frequency_hz"] <= hi
            or not 0 <= m["final_bracket_width_hz"] <= hi-lo
            or not abs(m["residual"]) <= opts["residual_tol"]
            or not abs(m["surface_residual"]) <= opts["residual_tol"]):
        raise ValueError("Invalid mode or failed boundary residual")
    counts, vectors, shells = {}, {}, {}
    for region in ("inner", "outer"):
        counts[region], end = _direct_nodes(directory/f"result_mode1_{region}.csv", region)
        radius, mass, pressure, w, v = end
        shells[region] = (radius, mass, pressure)
        # Native match_cells divides W and V by R^3 and R^2. Cancel (r/R)^2
        # before independently reconstructing the normalized determinant.
        x = w * (radius / result["radius_m"])
        norm = math.hypot(x, v)
        vectors[region] = (x/norm, v/norm)
    (ri, mi, pi), (ro, mo, po) = shells["inner"], shells["outer"]
    eps = 128*np.finfo(float).eps
    if (min(mi, mo, pi, po) <= 0 or not math.isclose(pi, po, rel_tol=eps)
            or abs(ri-ro-m["match_radius_mismatch_m"]) > eps*result["radius_m"]
            or abs(mi-mo-m["match_mass_mismatch_kg"]) > eps*result["mass_kg"]):
        raise ValueError("Inconsistent matching shell")
    (a, b), (c, d) = vectors["inner"], vectors["outer"]
    if not math.isclose(a*d-b*c, m["residual"], rel_tol=0, abs_tol=eps):
        raise ValueError("Profile and native matching determinants disagree")
    # The two arbitrary normalizations can differ by an overall sign.
    if ((a < 0) != (c < 0)) != ((b < 0) != (d < 0)):
        raise ValueError("Unresolved node at the match point")
    if counts != m["nodes"] or any(sum(leg[k] for leg in counts.values()) != order for k in ("W", "V")):
        raise ValueError("Requested radial order disagrees with profile node counts")


def _name_direct_mode(directory, opts, order):
    """Remove the native f/p1 slot names and unused second-slot zero values."""
    path = directory/"result.json"
    raw = _valid_result(path)
    mode = {k[2:]: value for k,value in raw.items() if k.startswith("f_")}
    mode["frequency_hz"] = mode.pop("hz")
    mode["input_bracket_hz"] = [opts["frequency_lo"][0], opts["frequency_hi"][0]]
    mode["final_bracket_width_hz"] = mode.pop("bracket_hz")
    mode.update(order=order, label="f" if order == 0 else f"p{order}",
                nodes=raw["node_counts"]["f"], ell=2)
    result = {k:v for k,v in raw.items() if not k.startswith(("f_", "p1_"))
              and k not in ("node_counts", "node_identity_pass")}
    result.update(task="mode", mode=mode, identity_scope="matched_quadrupole_local_node_count")
    try:
        _check_direct_mode(directory, result, opts, order)
    except ValueError:
        result["status"] = "identity_or_profile_failed"
        mode["label"] = None
        mode["trial_frequency_hz"] = mode.pop("frequency_hz")
        atomic_json(path, result)
        raise
    atomic_json(path, result)


def cell_artifact(table,task,options,upstream=None,*,require_f_p1=True,order=None,bracket_hz=None):
    """Build/reuse native coefficients, background and modes independently.
    The manifest references parents; the mode directory never contains a full
    background CSV. Matched shots still integrate their coupled ODEs.

    For task="mode", order=0 selects f and any positive integer n selects
    a local p_n candidate in a supplied bracket_hz=(lo, hi). This does not
    establish uniqueness of all roots within an arbitrary search interval.
    """
    if task not in ("coefficients","star","spectrum","shot","mode"):raise ValueError(task)
    if task == "mode":
        opts = _single_mode_options(options, order, bracket_hz)
    else:
        if order is not None or bracket_hz is not None:
            raise ValueError("order and bracket_hz require the mode stage")
        opts = effective_options(options)
    table=Path(table).expanduser().resolve()
    if task=="spectrum" and not opts["emit_mode_profiles"]:
        raise ValueError("Spectrum requires profiles for node identification")
    if opts["target_mass_kg"]==0:
        # Native pc bounds are inactive for fixed central pressure.
        opts.update(pc_lo_pa=1.2e34, pc_hi_pa=1.8e34)
    inferred=upstream_key(table)
    if inferred is not None and upstream is not None and inferred!=upstream:raise ValueError("Conflicting EOS parent identity")
    upstream=upstream if upstream is not None else inferred
    root=project_root();_,exe=_compile_solver()
    expected_table=sha256(table)
    def common():
        if sha256(table)!=expected_table:raise RuntimeError("EOS changed between stages")
        return {"table_sha256":expected_table,"upstream":upstream,"executable_sha256":sha256(exe),
                "sources":source_hashes(root,["python_frontend/compose_cowling","python_frontend/compose_eos",
                    "oscillation_source/support/src","oscillation_source/solutions/src","oscillation_source/solutions/app/cell_solve.f90"]),
                "compiler":build_key(exe),"python":python_identity(),"units":"SI","seed":None}
    copt={"alpha":opts["alpha"],"split_index":opts["split_index"]}
    def cspec():return {**common(),"options":copt,"interpolation":"native-monotone-PCHIP-g-logP-firstlaw-v1"}
    coeff=artifact("eos-coefficients",cspec,lambda d:_cell_request(d,exe,table,"coefficients",copt),
                   lambda d: _require_file(d/"result.coeff"),root=root)
    if task=="coefficients":return coeff
    bgopt={k:opts[k] for k in BG_KEYS}
    bgopt["mode_rtol"]=opts["rtol"]
    def bspec():return {**common(),"coefficients":coeff.ref("result.coeff"),"options":bgopt,
                       "boundary":"cell-pressure-cutoff-v1"}
    def validate_star(d):
        _require_file(d/"result.star");_require_file(d/"result_background.csv")
        _valid_result(d/"result.json")
        with (d/"result_background.csv").open() as f:
            rows=csv.DictReader(f);first=next(rows);last=first
            for row in rows:last=row
        if not math.isclose(float(last["p_pa"]),opts["p_cut_pa"],rel_tol=2e-10):
            raise ValueError("Background did not reach pressure boundary")
    bg=artifact("cell-background",bspec,lambda d:_cell_request(d,exe,table,"star",bgopt,coeff.path/"result.coeff"),
                validate_star,root=root)
    if task=="star":return bg
    def mspec():return {**common(),"coefficients":coeff.ref("result.coeff"),
                       "background_state":bg.ref("result.star"),"background_profile":bg.ref("result_background.csv"),
                       "options":opts,"boundary":"matched-or-outward-Cowling-l2",
                       **({"radial_order": order} if task == "mode" else {}),
                       "require_f_p1":bool(require_f_p1 and task=="spectrum" and opts["shooting"]=="matched")}
    def validate_mode(d):
        res=_valid_result(d/"result.json")
        if (d/"result_background.csv").exists():raise ValueError("Duplicate background output")
        if task=="mode":
            _check_direct_mode(d, res, opts, order)
        if task=="spectrum":
            for j,label in enumerate(("f","p1")[:opts["nmode"]],1):
                if res[label+"_hz"]<=0 or abs(res[label+"_residual"])>opts["residual_tol"]:raise ValueError("Invalid eigenmode")
                if opts["shooting"]=="matched":
                    for region in ("inner","outer"):_require_file(d/f"result_mode{j}_{region}.csv")
                    if require_f_p1 and not res["node_identity_pass"]:
                        raise ValueError("Native eigenmode node identity mismatch")
                else:_require_file(d/f"result_mode{j}.csv")
    def build_mode(d):
        native_task = "spectrum" if task == "mode" else task
        _cell_request(d, exe, table, native_task, opts, coeff.path/"result.coeff", bg.path/"result.star")
        if task == "mode":
            _name_direct_mode(d, opts, order)
    return artifact("cell-"+task, mspec, build_mode, validate_mode, root=root)

def _require_file(p):
    if not p.is_file() or p.stat().st_size==0:raise ValueError("Missing artifact: "+str(p))

def _valid_result(path):
    r=json.loads(path.read_text())
    if r.get("status")!="ok" or not all(math.isfinite(v) for v in r.values() if isinstance(v,(int,float))):
        raise ValueError("Invalid native result")
    if min(r["mass_kg"],r["radius_m"],r["admitted_eos_intervals"])<=0:raise ValueError("Invalid star")
    return r

def solve_cowling_spectrum(eos:EOSData | str | Path,pc_pa:float,frequency_lo_hz=(2000.0,6500.0),
                           frequency_hi_hz=(3000.0,8000.0),*,
                           target_mass_kg:float=0.0,p_cut_pa:float|None=None,
                           match_index:int=72,rtol:float=1e-9,mode_rtol:float=1e-9,
                           step_cap:float=0.05,mass_rtol:float=1e-10,
                           residual_tol:float=1e-6,
                           pc_bracket_pa:tuple[float,float]|None=None,
                           r_limit_m:float=1e6)->dict:
    """Solve the Cowling f- and p1-mode spectrum on the given cold beta-equilibrated EOS.

    For custom brackets, f_hz and p1_hz name the first and second slots.
    Check node_identity_pass before identifying the roots as f and p1.

    By default the spectrum is computed directly at ``pc_pa`` (``target_mass_kg=0``
    skips the mass-closure bisection). Pass an explicit ``target_mass_kg>0`` to
    instead bisect the central pressure until the TOV mass closes on that target.

    Default frequency brackets follow the Fortran cell_solve defaults so that a
    causal beta-equilibrated EOS typically yields both the f-mode (~2-3 kHz) and the p1-mode
    (~7-8 kHz) without caller tuning. ``frequency_lo_hz``/``frequency_hi_hz`` are
    ``(f_low, p1_low)``/``(f_high, p1_high)`` Hz; the f-mode is bracketed in
    ``[f_low, f_high]`` and the p1-mode in ``[p1_low, p1_high]``.
    """
    with tempfile.TemporaryDirectory(prefix='compose-cowling-') as td0:
        td=Path(td0);table=_normalised_file(eos,td)
        if p_cut_pa is None:p_cut_pa=_surface_pressure(eos)
        lo=list(map(float,frequency_lo_hz));hi=list(map(float,frequency_hi_hz))
        if len(lo)!=2 or len(hi)!=2:raise ValueError("frequency brackets must be [f,p1]")
        if pc_bracket_pa is None:
            pc_lo,pc_hi=0.65*pc_pa,1.45*pc_pa
        else:
            if len(pc_bracket_pa)!=2:
                raise ValueError("pc_bracket_pa must contain exactly two pressures")
            pc_lo,pc_hi=map(float,pc_bracket_pa)
            if not np.all(np.isfinite([pc_lo,pc_hi])) or pc_lo<=0 or pc_hi<=pc_lo:
                raise ValueError("pc_bracket_pa must be finite, positive and strictly increasing")
            pc_pa=float(np.sqrt(pc_lo*pc_hi))
        opts=dict(match_index=match_index,pc_pa=pc_pa,p_cut_pa=p_cut_pa,r0_m=10.,
                  r_limit_m=r_limit_m,target_mass_kg=target_mass_kg,
                  pc_lo_pa=pc_lo,pc_hi_pa=pc_hi,rtol=rtol,mode_rtol=mode_rtol,
                  step_cap=step_cap,mass_rtol=mass_rtol,frequency_lo=lo,frequency_hi=hi,
                  root_atol_hz=1e-8,residual_tol=residual_tol,nmode=2)
        return _cell_result(table,"spectrum",opts)
