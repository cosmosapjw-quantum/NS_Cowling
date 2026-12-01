"""Direct original-CSV verification of the preserved G30M constraints.

No fit and no changes to the accepted engineering tolerance are made here.
The raw archive was downloaded from the GFZ publisher's observed file link.
"""
from pathlib import Path
import json, hashlib, csv, io, zipfile
import numpy as np

ROOT=Path(__file__).resolve().parent

def series(blob):
    text=blob.decode('latin1')
    answer=[]
    for block in text.split('Data Series Information')[1:]:
        lines=list(csv.reader(io.StringIO(block),delimiter=';'))
        name=next(row[3] for row in lines if row and row[0]=='Name:')
        header=next(i for i,row in enumerate(lines) if row and row[0]=='Meas. Pts.')
        cols=lines[header]
        values=[]
        for row in lines[header+2:]:
            if row and row[0].isdigit():values.append(row)
        answer.append((name,cols,values))
    return answer

def verify(archive,data_file,output):
    z=zipfile.ZipFile(archive)
    freq='Rudolf-et-al-2016_datasets/Oscillatory/G30M/G30M_GFZ_Frequency Sweep_.csv'
    csr='Rudolf-et-al-2016_datasets/CSR_ALL_FlowCurve Data_.csv'
    fs=series(z.read(freq))
    saved=json.loads(Path(data_file).read_text())
    observed=np.array([[float(x) for x in row[1:4]] for row in fs[0][2]])
    assert observed.shape==(17,3)
    np.testing.assert_array_equal(observed,np.array(saved['data']))
    cs=next(a for a in series(z.read(csr)) if a[0]=='CSR G30M GFZ')
    plateau=np.array([[float(x) for x in row[1:4]] for row in cs[2][5:16]])
    assert len(plateau)==saved['plateau_count']==11
    assert [float(plateau[:,2].min()),float(plateau[:,2].max())]==saved['eta']
    repeated=[]
    for name,cols,rows in fs[1:]:
        a=np.array([[float(x) for x in row[1:4]] for row in rows])
        assert np.array_equal(a[:17,0],observed[:,0])
        repeated.append({'name':name,'rows':len(a),'overlap_rows':17,
                         'maximum_relative_storage_change':float(np.max(abs(a[:17,1]/observed[:,1]-1))),
                         'maximum_relative_loss_change':float(np.max(abs(a[:17,2]/observed[:,2]-1)))})
    result={'source_url':'https://datapub.gfz-potsdam.de/download/10.5880.GFZ.4.1.2016.001/Rudolf-et-al-2016_datasets.zip',
        'archive_sha256':hashlib.sha256(Path(archive).read_bytes()).hexdigest(),
        'archive_bytes':Path(archive).stat().st_size,
        'csv_hashes':{k:hashlib.sha256(z.read(k)).hexdigest() for k in (freq,csr)},
        'data_sha256':hashlib.sha256(Path(data_file).read_bytes()).hexdigest(),
        'first_sweep_exact_numeric_match':True,'frequency_rows':17,
        'viscosity_plateau_rows_1based':[6,16],
        'viscosity_range_Pas':saved['eta'],
        'plateau_shear_rate_s':[float(plateau[:,0].min()),float(plateau[:,0].max())],
        'overlap_replicates':repeated,
        'scope':'Publisher raw-data revalidation, not new measurements. Overlap reproducibility is descriptive, not a confidence guarantee or independent sample validation.'}
    Path(output).write_text(json.dumps(result,indent=2)+'\n')
    return result

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path,default=ROOT/'external/gfz/Rudolf-et-al-2016_datasets.zip')
    p.add_argument('--data',type=Path,default=ROOT/'material/data/gfz_fs1.json')
    p.add_argument('--output',type=Path,default=ROOT/'results/gfz_source_verification.json')
    a=p.parse_args();print(json.dumps(verify(a.archive,a.data,a.output),indent=2))
