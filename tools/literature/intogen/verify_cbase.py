# SPDX-License-Identifier: GPL-3.0-or-later
"""Run generated IntOGen v2023 CBaSE controls offline. Requires Python 3.11+ for the harness."""
import shutil, zipfile
from pathlib import Path
import io, os, csv, sys, gzip, math, hashlib, json, argparse, itertools, subprocess

SOURCE_SHA='4d7488f44390a89834187131a6d1b55a9bd9685304f8c161ef98df93bbc5a2fa'
FILES=('quintuplets.txt','COSMIC_genes_v80.txt','Wang_cell_essential_genes.txt','zero_genes.txt',
       'trinucleotide_occurrences_exons.txt','codons_by_gene.txt.gz')

def sha(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def prepare(folder, total=None):
    folder.mkdir(parents=True)
    data=folder/'cbase'
    data.mkdir()
    names=['A','B','C','D','E','F','G','H','I','OR2TEST','FILTERED']
    contexts=[''.join(t) for t in itertools.product('ACGT',repeat=3)]
    legacy=sorted(contexts,key=lambda t:(t[1],t[0],t[2]))
    def write(file,text):
        file.write_bytes(text.encode('ascii'))
    write(data/FILES[0],''.join(''.join(t)+'\n' for t in itertools.product('ACGT',repeat=5)))
    write(data/FILES[1],'\n'.join(names[:-2])+'\n')
    write(data/FILES[2],'OR2TEST\nFILTERED\n')
    write(data/FILES[3],'FILTERED\n')
    write(data/FILES[4],''.join(t+'\t0.015625\n' for t in legacy))
    raw=''.join('>\t'+gene+'\n16\t4\t2\n33\t25\t20\n' for gene in names)
    (data/FILES[5]).write_bytes(gzip.compress(raw.encode('ascii'),mtime=0))
    cohort=['Gene\tmut_eff\tmut_nuc\tcontext\n']
    vep=['#Uploaded_variation\tLocation\tConsequence\tSYMBOL\n']
    terms={'utr-3':'3_prime_UTR_variant','intron':'intron_variant','missense':'missense_variant',
           'coding-synon':'synonymous_variant','nonsense':'stop_gained'}
    def add(gene,term,k,alt):
        cohort.append(f'{gene}\t{term}\t{alt}\t{k}\n')
        pos=3*k+2
        vep.append(f'v__s__{contexts[k][1]}__{alt}__{pos}\t1:{pos}\t{terms[term]}\t{gene}\n')
    for i,t in enumerate(contexts):
        for b in 'ACGT':
            if b!=t[1]:
                add('NEUTRAL','utr-3',i,b)
    for i,(gene,counts) in enumerate(zip(names,[(2,0,0),(1,1,0),(3,0,0),(4,1,1),(1,0,1),(6,0,1),
                                                 (3,1,2),(13,0,5),(17,2,8),(4,0,1),(6,1,2)])):
        for n,(term,k,alt) in zip(counts,[('missense',contexts.index('GCC'),'A'),
                                          ('nonsense',contexts.index('ACA'),'T'),
                                          ('coding-synon',contexts.index('CCA'),'T')]):
            for _ in range(n):
                add(gene,term,k,alt)
    if total is not None:
        while len(cohort)-1<total:
            add('PADDING','intron',0,'G')
    write(folder/'cohort.tsv',''.join(cohort))
    write(folder/'vep.tsv',''.join(vep))
    write(folder/'ref.fa','>chr1\n'+''.join(contexts)+'\n')
    return len(cohort)-1

def original(python, script, folder, output, seed):
    output.mkdir(parents=True)
    if sha(script)!=SOURCE_SHA:
        raise ValueError('Use the pinned IntOGen v2023 script')
    driver="""import sys, random, numpy as np
assert sys.version_info[:2] == (2,7)
random.seed(int(sys.argv[1]))
np.random.seed(int(sys.argv[1]))
sys.argv=sys.argv[2:]
execfile(sys.argv[0],{'__file__':sys.argv[0],'__name__':'__main__'})
"""
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    with (output/'log.txt').open('wb') as log:
        subprocess.run([str(python),'-B','-E','-s','-c',driver,str(seed),str(script),str(folder/'cohort.tsv'),
                        str(folder/'cbase'),'0'],cwd=output,env=env,stdout=log,stderr=log,timeout=360,check=True)
    return (output/'q_values_output.txt').read_text()

CASES=(('small',None,2), ('mix',12000,4), ('large',65001,6))

def tables(folder):
    return {name:(folder/name).read_text() for name in ('q_values_output.txt','output_data_preparation.txt')}

def check(condition, reason):
    if not condition:
        raise ValueError(reason)

def verify(root, java, jar, runtime, oracle):
    report=dict(source=SOURCE_SHA, jar=sha(jar), verifier=sha(__file__), seed=17,
                exits={}, cases={}, runtime=sha(runtime))
    def invoke(case, code, *args):
        output=root/case
        p=subprocess.run([java,'-jar',jar,'intogen',*args,'--out',output],
                         cwd=root,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=420)
        report['exits'][case]=p.returncode
        if p.returncode==3 and code!=3:
            raise FileNotFoundError('Missing runtime or dependency. Inspect '+str(output/'WARNINGS.md'))
        check(p.returncode==code,case+' unexpected exit. '+p.stdout.decode('utf8','replace')[-720:])
        check(json.loads((output/'analysis-status.json').read_text())['exit_code']==code,case+' wrong status')
        check(not (output/'work').exists() and not (output/'products').exists(),case+' incomplete transaction')
        if code:
            check(('SKIP3' if code==3 else 'FAIL2') in (output/'WARNINGS.md').read_text(),case+' missing notice')
            for f in ('cohort.tsv','cbase.tsv.gz','output_data_preparation.txt','simulations.tsv','runtime.tsv'):
                check(not (output/f).exists(),case+' retained a partial result')
        return output
    for name,n,model in CASES:
        folder=root/('input-'+name)
        if not folder.exists():
            prepare(folder,n)
        count=len((folder/'cohort.tsv').read_text().splitlines())-1
        vep=['--vep',folder/'vep.tsv','--reference',folder/'ref.fa']
        prepared=invoke('prepare-'+name,0,'cbase-prepare',*vep)
        check((prepared/'cohort.tsv').read_text()==(folder/'cohort.tsv').read_text(),name+' VEP mismatch')
        source=vep if name=='small' else ['--mutations',prepared/'cohort.tsv']
        output=invoke(name,0,'cbase-original',*source,'--datasets',folder if name=='mix' else folder/'cbase',
                      '--python',runtime,'--seed','17','--timeout-seconds','360')
        ref=oracle[name]
        q=ref['q_values_output.txt'].splitlines()
        meta=(output/'cbase-model.txt').read_text().strip()
        expected=q[0].split('\t')[0]
        check(meta.split('\t')[0]==expected and (output/f'param_estimates_{model}.txt').is_file(),name+' wrong model')
        version=(output/'runtime.tsv').read_text().splitlines()[1].split('\t')
        mode=version[0]
        if mode=='python2-original':
            check(meta==q[0],name+' fitted parameters differ from the direct reference')
        with gzip.open(output/'cbase.tsv.gz','rt') as f:
            rows=f.read().splitlines()
        check(rows==q[1:] and len(rows)==10,name+' selection results differ from reference')
        check((output/'output_data_preparation.txt').read_text()==ref['output_data_preparation.txt'],
              name+' expected or observed mutation counts changed')
        stats=(output/'simulations.tsv').read_text().splitlines()[1]
        check(stats.split('\t')==[str(model),'9','900','900'],name+' incomplete simulation')
        warning=(output/'WARNINGS.md').read_text()
        check('P042' in warning and ('compatibility mode' in warning)==(mode=='python3-compatibility'),
              name+' runtime warning missing')
        diagnostics='numerical diagnostics' in warning
        if 'RuntimeWarning' in (output/'cbase.stderr').read_text(errors='replace'):
            check(diagnostics,name+' hidden numerical warning')
        report['cases'][name]=dict(model=model, fitted=meta, version=version, runtime_diagnostic=diagnostics,
            substitutions=count, genes=len(rows)-1, retained=900, exact_selection_table=True,
            exact_preparation=True, same_parameters=meta==q[0], compressed_sha256=sha(output/'cbase.tsv.gz'))
    folder=root/'input-small'
    invoke('missing',3,'cbase-original','--mutations',folder/'cohort.tsv','--datasets',root/'missing-data',
           '--python',runtime,'--seed','17')
    invoke('unavailable',3,'cbase-original','--mutations',folder/'cohort.tsv','--datasets',folder/'cbase',
           '--python',root/'absent-interpreter','--seed','17')
    (root/'bad.tsv').write_text('Gene\tmut_eff\tmut_nuc\tcontext\nA\tmissense\tA\t0\n')
    invoke('invalid',2,'cbase-original','--mutations',root/'bad.tsv','--datasets',folder/'cbase',
           '--python',runtime,'--seed','17')
    report['status']='PASS'
    (root/'comparison.json').write_text(json.dumps(report,indent=2)+'\n')
    return report

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--java',default='java')
    parser.add_argument('--jar',required=True,type=Path)
    parser.add_argument('--python',required=True,type=Path,help='Interpreter for the adapter')
    parser.add_argument('--work',required=True,type=Path)
    m=parser.add_mutually_exclusive_group(required=True)
    m.add_argument('--recorded',type=Path,help='Use the original control tables in CBASE.json')
    m.add_argument('--original-python',type=Path,help='Python 2.7 with dependencies for a fresh reference run')
    a=parser.parse_args()
    if not a.jar.is_file() or not a.python.is_file() or not shutil.which(a.java) or not (a.recorded or a.original_python).is_file():
        raise FileNotFoundError('Supply Java, JAR, Python executable and reference option')
    root=a.work.resolve()
    root.mkdir(parents=True)
    with zipfile.ZipFile(a.jar) as jar:
        source=gzip.decompress(jar.read('org/jlinalg/omics/intogen/cbase.py.gz'))
    check(hashlib.sha256(source).hexdigest()==SOURCE_SHA,'Incorrect upstream script')
    if a.recorded:
        record=json.loads(a.recorded.read_text(encoding='utf8'))
        check(record['runtime']['source_sha256']==SOURCE_SHA,'Unexpected recorded version')
        oracle=record['original_output']
    else:
        oracle={}
        script=root/'cbase.py'
        script.write_bytes(source)
        for name,n,_ in CASES:
            folder=root/('input-'+name)
            prepare(folder,n)
            dest=root/('reference-'+name)
            original(a.original_python.resolve(),script,folder,dest,17)
            oracle[name]=tables(dest)
    result=verify(root,shutil.which(a.java),a.jar.resolve(),a.python.resolve(),oracle)
    print('PASS', {name:r['genes'] for name,r in result['cases'].items()})
    return 0

if __name__=='__main__':
    try:
        sys.exit(main())
    except (FileNotFoundError,ImportError) as e:
        print('SKIP3.',e,'Provide the missing input or runtime and use a fresh work directory.',file=sys.stderr)
        sys.exit(3)
    except Exception as e:
        print('FAIL2.',e,'Inspect logs, runtime versions and seed before retrying.',file=sys.stderr)
        sys.exit(2)
