"""SNVstory score comparison. Fetch reference bytes only in memory. CPython 3.8."""
import argparse
import ast
import concurrent.futures
import csv
import gc
import gzip
import hashlib
import io
import json
import math
import os
from pathlib import Path
import pickle
import subprocess
import tempfile
import time
import types
import urllib.request
import warnings

import numpy as np
import scipy
from scipy import sparse
import pandas as pd
import xgboost as xgb
from sklearn.svm import SVC
import sklearn

PINS = {
    "igm_churchill_ancestry/utilities/vcf2sparse.py": "5603dc4c351b61d67bb3987308d40e7ed5eadfd1ee081c245ba9a3e6e9c6a371",
    "igm_churchill_ancestry/utilities/parsing.py": "c4a50eacec33e4094355ee77826e8c293614821aa7fa0c4944c8b13bd5191a1a",
    "igm_churchill_ancestry/utilities/plot_ancestry.py": "21c56ed4ed9b395d58b90ae678bf7b8882bb3f5a92c4e91072efffcc490f7acc",
    "igm_churchill_ancestry/utilities/utilities.py": "0b744f70dd32e75805f05a6212fa3fc0ceba71c2c33d35694a29df1c908e09b2",
    "igm_churchill_ancestry/pipelines/variables.py": "123009ac875a16c86cd4b2c2555d2840f03be756d4afd9cedb635b9b83a6aba7",
    "igm_churchill_ancestry/pipelines/ancestry_prediction.py": "cc397a94ec5460b5b03b83c86343257827e94b218f344f9fbdc0bfb9c4486711"
}
ROOT = 'https://igm-public-dropbox.s3.amazonaws.com/snvstory/resource_dir/'


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def rows(p):
    with p.open(newline='', encoding='utf8') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def sha(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda: f.read(1024*1024), b''):
            h.update(b)
    return h.hexdigest()


class Numeric(pickle.Unpickler):
    """Only invoked on verified first-party model bytes, never on user input."""
    def find_class(self, module, name):
        return {('sklearn.svm._classes','SVC'): SVC,
                ('numpy','dtype'): np.dtype,
                ('numpy','ndarray'): np.ndarray,
                ('numpy.core.multiarray','scalar'): np.core.multiarray.scalar,
                ('numpy.core.multiarray','_reconstruct'): np.core.multiarray._reconstruct}[(module, name)]


def download(row):
    size = int(row['bytes'])
    check(row['url']==ROOT+row['path'], 'unknown source')
    check((row['path'],row['sha256']) in FILES.items(),'invalid reference pin')

    def part(i):
        last = min(i+chunk,size)-1
        req = urllib.request.Request(row['url'],headers={'Range':'bytes=%d-%d'%(i,last)})
        for attempt in range(4):
            try:
                with urllib.request.urlopen(req,timeout=120) as f:
                    b = f.read(last-i+2)
                    check(len(b)==last-i+1 and f.status==206, 'incomplete range')
                    return i,b
            except Exception:
                if attempt == 3:
                    raise
                time.sleep(2)

    chunk = 16*1024*1024
    buf = bytearray(size)
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
        for start in range(0,size,12*chunk):
            for i,b in pool.map(part,range(start,min(start+12*chunk,size),chunk)):
                buf[i:i+len(b)] = b
    check(hashlib.sha256(buf).hexdigest()==row['sha256'], 'model has changed')
    return buf

def bind(src):
    # Compile only the original named definitions, avoiding plotting and cloud imports.
    selected = {'join_paths','variables','parse_multisample_vcf','genotype_dictionary','load_snp_order',
                'vcf_to_json','json_to_sparse_matrix','predict_ancestry','get_score_normalizers'}
    binding = dict(np=np,pd=pd,scipy=scipy,sparse=sparse,xgb=xgb,json=json,warnings=warnings,
                   pickle=types.SimpleNamespace(load=lambda f:Numeric(f).load()))
    for path, pin in PINS.items():
        p = src/path
        check(sha(p)==pin, 'source changed: '+path)
        tree = ast.parse(p.read_text(encoding='utf8'))
        tree.body = [n for n in tree.body if isinstance(n,(ast.ClassDef,ast.FunctionDef)) and n.name in selected]
        exec(compile(tree,str(p),'exec'),binding)
    check(selected <= set(binding),'missing upstream method')
    return binding


def simulate(order_files, mappings, build):
    # Several distinct sparse patterns, including phased, repeated and partially missing calls.
    header = ['#CHROM','POS','ID','REF','ALT','QUAL','FILTER','INFO','FORMAT','S1','S2','S3']
    lines = ['##fileformat=VCFv4.2','\t'.join(header)]
    for key,file in order_files.items():
        conv = converter(key,build)
        reverse = {v:k for k,v in json.loads(mappings[conv]).items()} if conv else None
        i = 0
        for j,loc in enumerate(file.decode().splitlines()):
            if j%29: continue
            if reverse is not None:
                if loc not in reverse: continue
                loc = reverse[loc]
            cols = loc.split('_')
            if len(cols)!=4: continue
            c,pos,ref,alt = cols
            cell = ['0/0','1|0','1/1','./.','0|1','1|1','0/.']
            row = [c,pos,'.',ref,alt,'40','PASS','.','GT:DP']
            lines.append('\t'.join(row+[cell[(i+t)%7]+':25' for t in (0,2,5)]))
            if i==0:
                lines.append('\t'.join(row+['1/1:30','0/0:25','0|1:30']))
            i+=1
        check(i>30, 'insufficient mapped observations for '+key)
    return lines


def converter(key,build):
    if key.startswith('gnomAD'):
        return 'hg38_liftoverAIMs' if build=='38' else None
    if build=='38': return None
    return 'SGDP.json' if key.startswith('SGDP') else '1kGP.nygc'


def distributions(core, meta, model, raw, data, build, inputs, idx, dtype, matrices):
    key = inputs[model]
    attr = data[key+'.json']
    conv = converter(model,build)
    def open_file(name, mode='r'):
        if mode=='rb':
            return io.BytesIO(raw)
        b = data[conv] if name==conv else data[key] if name.endswith('.txt') else attr
        return io.StringIO(b.decode())
    core['open'] = open_file
    core['glob'] = types.SimpleNamespace(glob=lambda name:[raw if name.endswith('.bin') else name])
    kind = 'xgb' if model.startswith('gnomAD') else 'svm'
    order = core['load_snp_order']('attr')
    calls = []
    for col in range(9,12):
        if (key,col) in matrices:
            mat=matrices[key,col]
        else:
            records = core['parse_multisample_vcf'](idx,False,col)
            container = core['vcf_to_json'](records,'sgdp/' if model.startswith('SGDP') else 'attr/',conv)
            mat = core['json_to_sparse_matrix'](container,order)
            if kind=='xgb':
                mat=mat.astype(np.int64 if dtype=='int64' else np.int32)
            matrices[key,col]=mat
        check(mat.nnz>0, 'empty fixture')
        dist, label = core['predict_ancestry'](mat,'models',len(meta.LABS_CONVERTER[model]),model_type=kind)
        calls.append((dist[0].tolist(),int(label),int(mat.nnz)))
    del core['open'],core['glob']
    return calls

def model_id(path):
    if path.startswith('1k_genomes/'): return '1kGP_'+path.split('/')[2]
    if path.startswith('sgdp/'): return 'SGDP_continental'
    if path.startswith('continental/'): return 'gnomAD_continental'
    return 'gnomAD_'+path.split('/')[1]


def validate_results(directory, ref, core, meta, lines):
    probabilities = rows(directory/'probabilities.tsv')
    calls = rows(directory/'calls.tsv')
    expected = {}
    for sample in range(3):
        raw = {k:v[sample][0] for k,v in ref.items()}
        if len(raw)==10:
            weighted = core['get_score_normalizers'](pd.Series(raw,dtype='object'),meta)[0]
        else:
            weighted = {k:np.asarray(a)*raw['gnomAD_continental'][4 if k.endswith('eur') else 3]
                        if not k.endswith('continental') else a for k,a in raw.items()}
        for k,values in raw.items():
            for i,val in enumerate(values):
                t = ('S'+str(sample+1),k,meta.LABS_CONVERTER[k][i][0])
                expected[t] = (val,float(weighted[k][i]))
    max_errors = dict(xgb=0.0,svm=0.0)
    check(len(probabilities)==len(expected), 'wrong probability count')
    for row in probabilities:
        t = (row['sample'],row['model'],row['label'])
        kind = 'xgb' if t[1].startswith('gnomAD') else 'svm'
        tol = 2e-6 if kind=='xgb' else 1e-10
        for field, value in zip(('probability','weighted_probability'),expected.pop(t)):
            err = abs(value - float(row[field]))
            check(err<=tol,(t,field,value,row[field],err))
            max_errors[kind]=max(max_errors[kind],err)
    check(len(calls)==3*len(ref),'incomplete calls')
    keys = set()
    for row in calls:
        k = row['model']
        sample = int(row['sample'][1:])-1
        _,label,nnz=ref[k][sample]
        check(row['label']==meta.LABS_CONVERTER[k][label][0] and int(row['nonzero'])==nnz, row)
        keys.add((k,sample))
    check(len(keys)==len(calls),'duplicate assignments')
    return dict(rows=len(lines)-2, models=len(ref), probabilities=len(probabilities),
                matched_calls=len(calls), maximum_absolute_error=max_errors)


def compare(args, root, build, profile, core, jars, manifest, dtype='int64'):
    root=root/(build+'-'+dtype)
    root.mkdir()
    matrices={}
    meta = core['variables']('unused')
    refs = root/(build+'-ref')
    subprocess.run([args.java,'-jar',jars[0],'snvstory','references','--models',profile,
                    '--build',build,'--out',refs,'--no-config','--no-log'],check=True,cwd=root)
    files = rows(refs/'references.tsv')
    check(len(files)==(17 if profile=='all' else 7),'unexpected file count')
    data, order, inputs = {}, {}, {}
    for record in files:
        key = record['path']
        if key.endswith('.txt'):
            name = model_id(key)
            order[name] = data[name] = download(record)
            aux = next(x for x in manifest if x['path'].startswith(key.rsplit('/',1)[0]+'/') and x['path'].endswith('.json'))
            data[name+'.json'] = download(aux)
        elif key.endswith('.json'):
            name = next(n for n in ('hg38_liftoverAIMs','1kGP.nygc','SGDP.json') if n in key)
            data[name] = download(record)
    lines=simulate(order,data,build)
    fixture=root/('example'+build+'.vcf.gz')
    with gzip.open(fixture,'wt',newline='\n') as w:
        w.write('\n'.join(lines)+'\n')
    dirs = [root/(build+'-run'+str(i)) for i in range(len(jars))]
    workers = []
    ref = {}
    try:
        for jar,directory in zip(jars,dirs):
            cmd=[args.java,'-Xmx1600m','-jar',jar,'snvstory','predict','--models',profile,
                 '--build',build,'--resources','-','--xgb-input',dtype,'--input',fixture,'--out',directory,'--no-config','--no-log']
            workers.append(subprocess.Popen(cmd,cwd=root,stdin=subprocess.PIPE))
        for r in files:
            key = r['path']
            if key.endswith('.txt'):
                buf = data[model_id(key)]
            elif key.endswith('.json'):
                buf = data[next(n for n in ('hg38_liftoverAIMs','1kGP.nygc','SGDP.json') if n in key)]
            else:
                buf = download(r)
            for proc in workers:
                for pos in range(0,len(buf),4*1024*1024):
                    proc.stdin.write(memoryview(buf)[pos:pos+4*1024*1024])
                proc.stdin.flush()
            if key.endswith(('.p','.bin')):
                model=model_id(key)
                inputs[model] = '1kGP_continental' if model.startswith('1kGP') else model
                ref[model]=distributions(core,meta,model,buf,data,build,inputs,lines,dtype,matrices)
                print('Compared upstream scores for',model,flush=True)
            del buf
            gc.collect()
        for p in workers:
            p.stdin.close()
            check(p.wait(timeout=240)==0, 'Java failed')
    finally:
        for p in workers:
            if p.poll() is None:
                p.kill()
                p.wait()
    for directory in dirs[1:]:
        for name in ('probabilities.tsv','calls.tsv','references.tsv'):
            check(sha(directory/name)==sha(dirs[0]/name),name+' differs between packages')
    result=validate_results(dirs[0],ref,core,meta,lines)
    result.update(xgb_input=dtype,references_sha256=sha(refs/'references.tsv'), bytes_streamed=sum(int(r['bytes']) for r in files))
    if profile=='gnomad':
        for jar,directory in zip(jars,dirs):
            dest = root/(directory.name+'-bad')
            first=files[0]
            cmd=[args.java,'-jar',jar,'snvstory','predict','--models',profile,
                 '--build',build,'--resources','-','--input',fixture,'--out',dest,'--no-config','--no-log']
            p=subprocess.run(cmd,input=bytes(int(first['bytes'])),capture_output=True,timeout=60)
            check(p.returncode==2 and b'SHA-256' in p.stderr and not (dest/'calls.tsv').exists(),'checksum gate')
        result['corrupt_reference_exit']=2
    return result


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ('java','jar','source','out','second-jar','second-out'):
        ap.add_argument('--'+k,required=not k.startswith('second'),type=lambda x:Path(x).absolute())
    ap.add_argument('--gnomad-only',action='store_true')
    options=ap.parse_args()
    jars=[options.jar]
    outputs=[options.out]
    if options.second_jar:
        jars.append(options.second_jar)
        outputs.append(options.second_out)
    check(all(o and not o.exists() for o in outputs),'use fresh report paths')
    check(xgb.__version__=='1.0.2' and sklearn.__version__=='0.24.1','restore pinned environment')
    binding=bind(options.source)
    manifest=json.loads(Path(__file__).with_name('resources.json').read_text())
    FILES={r['path']:r['sha256'] for r in manifest}
    versions=dict(xgboost=xgb.__version__,scikit_learn=sklearn.__version__,numpy=np.__version__,
                  pandas=pd.__version__,scipy=scipy.__version__)
    with tempfile.TemporaryDirectory() as td:
        result=dict(source_sha256=PINS,versions=versions,study_samples=False)
        result['build38']=compare(options,Path(td),'38','gnomad',binding,jars,manifest)
        result['build38_int32']=compare(options,Path(td),'38','gnomad',binding,jars,manifest,'int32')
        if not options.gnomad_only:
            result['build37']=compare(options,Path(td),'37','all',binding,jars,manifest)
        for jar,path in zip(jars,outputs):
            with path.open('x',encoding='utf8') as dest:
                json.dump(dict(result,jar_sha256=sha(jar)),dest,sort_keys=True,indent=2)
                dest.write('\n')
    print(result.get('build37',result['build38']))
