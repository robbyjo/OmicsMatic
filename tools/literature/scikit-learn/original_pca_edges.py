"""Compare original singleton and zero-component behavior against the packaged CLI."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import warnings

import numpy as np

from compare_original_pca import compare


EXTRA = {
    'singleton': (['a','b'], [[4,7]], None),
    'zero-components': (['a','b'], [[1,5],[2,8],[0,12]], 0),
    'singleton-zero-components': (['a','b'], [[4,7]], 0),
}


def hash_file(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def reference(name, root):
    import sklearn
    from sklearn.decomposition import PCA
    labels,values,k=EXTRA[name]
    x=np.array(values,dtype=float)
    names=np.array(['sample'+str(i+1) for i in range(len(x))])
    inp=root/'input.tsv'
    with inp.open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['sample',*labels])
        for n,row in zip(names,values):
            w.writerow([n,*row])
    with warnings.catch_warnings(record=True) as warn:
        warnings.simplefilter('always')
        est=PCA(svd_solver='full',whiten=False,n_components=k)
        exact=est.fit_transform(x.copy())
        full=PCA(svd_solver='full',whiten=False)
        scores=full.fit_transform(x.copy())
    selected=est.n_components_
    assert exact.shape==(len(x),selected)
    assert np.array_equal(scores[:,:selected],exact,equal_nan=True)
    np.savez_compressed(root/'source.npz',sample=names,feature=np.array(labels),scores=scores,vectors=full.components_.T,
                        singular=full.singular_values_,variance=full.explained_variance_,ratio=full.explained_variance_ratio_,means=full.mean_)
    data=dict(version=sklearn.__version__,input_sha256=hash_file(inp),selected_components=selected,
              solver='full',default_solver_checked=None,warnings=[{'type':w.category.__name__,'message':str(w.message)} for w in warn],
              source_array_sha256=hash_file(root/'source.npz'))
    (root/'source.json').write_text(json.dumps(data,indent=2)+'\n')


def run(args):
    args.out.mkdir(parents=True,exist_ok=False)
    cases={}
    for v,exe in [('1.3.2',args.python_132),('1.7.1',args.python_171)]:
        cases[v]={}
        for name,(_,_,k) in EXTRA.items():
            folder=args.out/(v+'-'+name)
            folder.mkdir()
            subprocess.run([str(exe),'-B',__file__,'--source',name,'--out',str(folder)],check=True)
            dest=folder/'java'
            cmd=[args.java,'-XX:ActiveProcessorCount=2','-jar',str(args.jar),'sklearn','pca','--matrix',str(folder/'input.tsv'),
                 '--reference-version',v,'--out',str(dest),'--no-config','--no-log']
            if k is not None:
                cmd+=['--components',str(k)]
            p=subprocess.run(cmd,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
            (folder/'java.log').write_text(p.stdout)
            if p.returncode:
                raise RuntimeError(f'Unexpected exit {p.returncode} from {v} on {name}: '+p.stdout[-1000:])
            result=compare(folder,dest)
            result['warnings_file_present']=(dest/'WARNINGS.md').is_file()
            cases[v][name]=result
    data=dict(status='passed',jar_sha256=hash_file(args.jar),cases=cases,case_count=sum(map(len,cases.values())),
              source_runner_sha256=hash_file(Path(__file__)))
    (args.out/'verified.json').write_text(json.dumps(data,indent=2)+'\n')
    print(data['case_count'],'singleton/zero-component fits passed')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--source',choices=EXTRA)
    p.add_argument('--java',default='java')
    p.add_argument('--jar',type=Path)
    p.add_argument('--python-132',type=Path)
    p.add_argument('--python-171',type=Path)
    args=p.parse_args()
    if args.source:
        reference(args.source,args.out)
    else:
        run(args)
